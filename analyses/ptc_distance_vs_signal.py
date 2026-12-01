"""Frameshift → premature stop codon (PTC) distance vs. NT-v3 signal intensity.

For every coding frameshift indel in the ClinVar indel cohort:
  1. Build the MANE Select transcript (spliced exons, strand-aware) from hg38.
  2. Apply the indel to the transcript sequence.
  3. Translate the mutated transcript from the annotated CDS start, and find the
     first stop codon at/after the variant codon (the frameshift-created PTC).
  4. Record the distance variant → PTC in
       * mRNA nucleotides (biological distance along the transcript), and
       * genomic bp (what the 64 kb NT-v3 window actually spans, incl. introns),
     plus exon junctions crossed and the NMD 50-nt rule status.
Then correlate those distances with the per-variant signals (BED/BigWig deltas,
MLM scores, global impact scores) and draw 2D scatter plots.

Run from clinvar_pipeline/ with its venv:
    cd clinvar_pipeline && .venv/bin/python ../analyses/ptc_distance_vs_signal.py
"""

from __future__ import annotations

import argparse
import ast
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
PIPE = HERE.parent / "clinvar_pipeline"

DEFAULT_VARIANTS = PIPE / "output/impact/indels_signaled_impacted.parquet"
DEFAULT_MANE = PIPE / "data/metadata/MANE_processed.csv"
DEFAULT_FASTA = Path.home() / ".vep/Homo_sapiens.GRCh38.dna.primary_assembly.fa"  # Ensembl GRCh38 (chroms "1".."X")
DEFAULT_FAI = Path.home() / ".cache/ptc_distance/hg38_ensembl_primary.fa.fai"  # built on first run
DEFAULT_OUT = HERE / "figures/ptc_distance"

STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Signals shown in the main scatter grid (all D_* columns get a correlation table).
PLOT_SIGNALS = [
    ("D_BED_stop_codon", "Δ stop_codon (BED)"),
    ("D_BED_ORF", "Δ ORF (BED)"),
    ("D_BED_exon", "Δ exon (BED)"),
    ("D_BED_protein_coding_gene", "Δ protein_coding_gene (BED)"),
    ("BED_max_abs", "BED max |Δ|"),
    ("BW_z_max_abs", "BigWig max |z|"),
    ("Global_z_mean_abs", "Global mean |z|"),
    ("Composite_mean", "Composite impact"),
    ("MLM_logprob_delta", "MLM log-prob Δ"),
    ("MLM_KL_max", "MLM KL max"),
    ("EMB_cosine_dist", "Embedding cosine dist"),
    ("LLR", "LLR"),
]


# ───────────────────────── genome access ─────────────────────────
class Fasta:
    """Minimal indexed FASTA reader (samtools .fai)."""

    def __init__(self, fa: Path, fai: Path):
        if not fai.exists():
            build_fai(fa, fai)
        self.fh = open(fa, "rb")
        self.idx = {}
        for line in open(fai):
            name, length, offset, lb, lw = line.split("\t")[:5]
            self.idx[name] = (int(length), int(offset), int(lb), int(lw))
        # accept both UCSC ("chr1") and Ensembl ("1") naming
        for name in list(self.idx):
            alias = name[3:] if name.startswith("chr") else "chr" + name
            self.idx.setdefault(alias, self.idx[name])
        self.idx.setdefault("chrM", self.idx.get("MT", (0, 0, 1, 1)))

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        """0-based half-open."""
        length, offset, lb, lw = self.idx[chrom]
        start0, end0 = max(0, start0), min(length, end0)
        if end0 <= start0:
            return ""
        b0 = offset + (start0 // lb) * lw + start0 % lb
        b1 = offset + (end0 // lb) * lw + end0 % lb
        self.fh.seek(b0)
        return self.fh.read(b1 - b0).replace(b"\n", b"").decode().upper()


def build_fai(fa: Path, fai: Path) -> None:
    """Write a samtools-compatible .fai (assumes fixed line width per record)."""
    print(f"  building FASTA index {fai} (one-time) …")
    fai.parent.mkdir(parents=True, exist_ok=True)
    out, name, length, offset, lb, lw, pos = [], None, 0, 0, 0, 0, 0
    with open(fa, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    out.append(f"{name}\t{length}\t{offset}\t{lb}\t{lw}\n")
                name = line[1:].split()[0].decode()
                length, lb, lw = 0, 0, 0
                offset = pos + len(line)
            else:
                if lb == 0:
                    lb, lw = len(line.rstrip(b"\r\n")), len(line)
                length += len(line.rstrip(b"\r\n"))
            pos += len(line)
    if name is not None:
        out.append(f"{name}\t{length}\t{offset}\t{lb}\t{lw}\n")
    if not out:
        raise RuntimeError(f"no FASTA records found in {fa}")
    fai.write_text("".join(out))


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


# ───────────────────────── transcripts ─────────────────────────
def load_mane(path: Path) -> tuple[dict, dict]:
    cols = ["Chromosome", "Feature", "Start", "End", "Strand", "transcript_id", "Parent"]
    m = pd.read_csv(path, usecols=cols, low_memory=False)
    m = m[m.Feature.isin(["exon", "CDS"])].copy()
    m["tx"] = m["transcript_id"].fillna(m["Parent"].str.replace("rna-", "", regex=False))
    exons, cds = {}, {}
    for (tx, feat), g in m.groupby(["tx", "Feature"]):
        rec = (g.Chromosome.iat[0], g.Strand.iat[0], sorted(zip(g.Start.astype(int), g.End.astype(int))))
        (exons if feat == "exon" else cds)[tx] = rec
    return exons, cds


def detect_convention(exons, cds, fasta, n=200) -> int:
    """Return start offset so that genomic 0-based start = Start - offset (1 → 1-based GFF, 0 → 0-based)."""
    best, best_ok = 1, -1
    txs = [t for t in list(cds)[:n] if t in exons]
    for off in (1, 0):
        ok = 0
        for tx in txs:
            chrom, strand, segs = cds[tx]
            seq = "".join(fasta.fetch(chrom, s - off, e) for s, e in segs)  # [s-off, e) works for both
            if strand == "-":
                seq = rc(seq)
            ok += seq[:3] == "ATG" and seq[-3:] in STOPS
        if ok > best_ok:
            best, best_ok = off, ok
    print(f"  coordinate convention: start offset={best} ({best_ok}/{len(txs)} CDS start ATG & end in stop)")
    return best


class Transcript:
    """Spliced transcript with per-base genomic coordinates (0-based), in mRNA orientation."""

    def __init__(self, tx, exons, cds, fasta, off):
        chrom, strand, ex = exons[tx]
        _, _, cd = cds[tx]
        self.chrom, self.strand = chrom, strand
        self.exon_iv = [(s - off, e) for s, e in ex]  # 0-based half-open, genomic ascending
        coords = np.concatenate([np.arange(s, e) for s, e in self.exon_iv])
        seq = "".join(fasta.fetch(chrom, s, e) for s, e in self.exon_iv)
        # exon-junction positions in mRNA coords (index of first base of each downstream exon)
        lens = [e - s for s, e in self.exon_iv]
        if strand == "-":
            seq, coords, lens = rc(seq), coords[::-1], lens[::-1]
        self.seq, self.coords = seq, coords
        self.junctions = np.cumsum(lens)[:-1]
        cds_g = [(s - off, e) for s, e in cd]
        cds_lo, cds_hi = cds_g[0][0], cds_g[-1][1] - 1
        pos_of = {g: i for i, g in enumerate(coords)}
        if strand == "+":
            self.cds_start, self.cds_end = pos_of[cds_lo], pos_of[cds_hi] + 1
        else:
            self.cds_start, self.cds_end = pos_of[cds_hi], pos_of[cds_lo] + 1
        self.pos_of = pos_of


def analyse_variant(row, T: Transcript):
    """Return dict of PTC features or a dict with 'fail' reason."""
    pos0 = int(row.pos) - 1
    ref, alt = row.ref.upper(), row.alt.upper()
    # trim shared prefix (VCF anchor base)
    k = 0
    while k < min(len(ref), len(alt)) and ref[k] == alt[k]:
        k += 1
    ref_t, alt_t, g0 = ref[k:], alt[k:], pos0 + k  # replaced genomic span [g0, g0+len(ref_t))
    span = list(range(g0, g0 + len(ref_t))) if ref_t else []
    anchor = g0 - 1 if not ref_t else None  # insertion: after genomic base g0-1
    # require the whole edited span inside one exon
    test = span if span else [anchor, anchor + 1]
    in_exon = [any(s <= g < e for s, e in T.exon_iv) for g in test]
    if not all(in_exon):
        return {"fail": "span_not_exonic"}
    ex_ids = {next(i for i, (s, e) in enumerate(T.exon_iv) if s <= g < e) for g in test}
    if len(ex_ids) > 1:
        return {"fail": "crosses_exon_boundary"}

    # build mutated mRNA in transcript orientation
    if T.strand == "+":
        if span:
            i0, i1 = T.pos_of[span[0]], T.pos_of[span[-1]] + 1
        else:
            i0 = i1 = T.pos_of[anchor] + 1
        ins = alt_t
    else:
        if span:
            i0, i1 = T.pos_of[span[-1]], T.pos_of[span[0]] + 1
        else:
            # mRNA order is reversed: insertion lands between anchor+1 and anchor, i.e. just before anchor
            i0 = i1 = T.pos_of[anchor]
        ins = rc(alt_t)
    ref_frag = T.seq[i0:i1]
    exp_ref = rc(ref_t) if T.strand == "-" else ref_t
    if ref_frag != exp_ref:
        return {"fail": "ref_mismatch"}
    if not (T.cds_start <= i0 < T.cds_end):
        return {"fail": "not_in_cds"}
    mut = T.seq[:i0] + ins + T.seq[i1:]
    shift = len(ins) - (i1 - i0)
    if shift % 3 == 0:
        return {"fail": "in_frame"}

    # first stop codon at/after the codon containing the variant, in the original frame
    var_codon = (i0 - T.cds_start) // 3
    ptc = None
    for c in range(var_codon, (len(mut) - T.cds_start) // 3):
        p = T.cds_start + 3 * c
        if mut[p : p + 3] in STOPS:
            ptc = p
            break
    if ptc is None:
        return {"fail": "no_stop_in_transcript"}

    # nt along mutated mRNA, first edited base → PTC first base (0 if the stop is the variant's own codon)
    dist_mrna = max(0, ptc - i0)
    # map PTC back to reference mRNA coords → genome
    ptc_ref_idx = ptc - shift if ptc >= i0 + len(ins) else i0
    ptc_ref_idx = int(np.clip(ptc_ref_idx, 0, len(T.coords) - 1))
    g_ptc = int(T.coords[ptc_ref_idx])
    g_var = int(T.coords[i0])
    dist_genomic = abs(g_ptc - g_var)
    junc_crossed = int(((T.junctions > i0) & (T.junctions <= ptc_ref_idx)).sum())
    last_junc = T.junctions[-1] if len(T.junctions) else None
    # NMD rule: PTC > 50 nt upstream of the last exon-exon junction (in reference coords)
    nmd = bool(last_junc is not None and (last_junc - ptc_ref_idx) > 50)
    orig_stop = T.cds_end - 3
    # decoy-frame control: first stop downstream of the edit in the third, never-translated frame
    post = i0 + len(ins)
    native_cls, ptc_cls = (T.cds_start + shift) % 3, T.cds_start % 3
    decoy_cls = ({0, 1, 2} - {native_cls, ptc_cls}).pop()
    p, decoy = post + ((decoy_cls - post) % 3), None
    while p + 3 <= len(mut):
        if mut[p : p + 3] in STOPS:
            decoy = p
            break
        p += 3
    return {
        "dist_decoy_stop_mrna_nt": (decoy - i0) if decoy is not None else np.nan,
        "fail": None,
        "strand": T.strand,
        "var_mrna_idx": i0,
        "var_cds_idx": i0 - T.cds_start,
        "cds_len": T.cds_end - T.cds_start,
        "rel_cds_pos": (i0 - T.cds_start) / (T.cds_end - T.cds_start),
        "ptc_mrna_idx": ptc,
        "ptc_codon": mut[ptc : ptc + 3],
        "dist_ptc_mrna_nt": dist_mrna,
        "dist_ptc_codons": dist_mrna // 3,
        "dist_ptc_genomic_bp": dist_genomic,
        "ptc_genomic_pos1": g_ptc + 1,
        "ptc_exon_junctions_crossed": junc_crossed,
        "ptc_beyond_orig_stop": ptc_ref_idx > orig_stop,
        "ptc_in_window_32kb": dist_genomic <= 32 * 1024,
        "nmd_predicted": nmd,
        "frame_shift": shift % 3,  # 1 = +1 frame, 2 = -1 frame
    }


# ───────────────────────── analysis / plots ─────────────────────────
def spearman_table(df, dist_cols, sig_cols, min_n=30):
    rows = []
    for s in sig_cols:
        y = pd.to_numeric(df[s], errors="coerce")
        for d in dist_cols:
            x = df[d]
            ok = x.notna() & y.notna()
            if ok.sum() < min_n or y[ok].nunique() < 3:
                continue
            rho, p = stats.spearmanr(x[ok], y[ok])
            rho_abs, p_abs = stats.spearmanr(x[ok], y[ok].abs())
            rows.append({"signal": s, "distance": d, "n": int(ok.sum()), "rho": rho, "p": p, "rho_vs_abs": rho_abs, "p_vs_abs": p_abs})
    return pd.DataFrame(rows)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    q[order] = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def binned_median(x, y, nbins=15):
    lx = np.log10(x + 1)
    edges = np.quantile(lx, np.linspace(0, 1, nbins + 1))
    edges = np.unique(edges)
    idx = np.clip(np.digitize(lx, edges[1:-1]), 0, len(edges) - 2)
    xs, med, lo, hi = [], [], [], []
    for b in range(len(edges) - 1):
        m = idx == b
        if m.sum() < 10:
            continue
        xs.append(10 ** np.median(lx[m]) - 1)
        q = np.quantile(y[m], [0.25, 0.5, 0.75])
        lo.append(q[0]); med.append(q[1]); hi.append(q[2])
    return np.array(xs), np.array(med), np.array(lo), np.array(hi)


NMD_COLORS = {True: "#2b6cb0", False: "#d97706"}


def scatter_grid(df, dist_col, xlabel, out_path, signals):
    sig = [(c, l) for c, l in signals
           if c in df.columns and pd.to_numeric(df[c], errors="coerce").notna().sum() >= 30]
    skipped = [c for c, _ in signals if c not in dict(sig)]
    if skipped:
        print(f"  (skipped, missing/empty for these variants: {skipped})")
    ncol = 4
    nrow = int(np.ceil(len(sig) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.6 * nrow), squeeze=False)
    d = df[df[dist_col].notna()]
    x_all = d[dist_col].to_numpy(float)
    for ax, (c, lab) in zip(axes.flat, sig):
        y = pd.to_numeric(d[c], errors="coerce").to_numpy(float)
        ok = np.isfinite(y)
        for nmd in (True, False):
            m = ok & (d["nmd_predicted"].to_numpy() == nmd)
            ax.scatter(x_all[m] + 1, y[m], s=4, alpha=0.25, lw=0, color=NMD_COLORS[nmd],
                       label=f"{'NMD' if nmd else 'NMD-escape'} (n={m.sum()})", rasterized=True)
        xs, med, lo, hi = binned_median(x_all[ok], y[ok])
        ax.fill_between(xs + 1, lo, hi, color="black", alpha=0.12, lw=0)
        ax.plot(xs + 1, med, color="black", lw=1.6)
        rho, p = stats.spearmanr(x_all[ok], y[ok])
        ax.set_xscale("log")
        ax.set_title(lab, fontsize=10)
        ax.text(0.02, 0.97, f"ρ={rho:+.2f}  p={p:.1e}\nn={ok.sum()}", transform=ax.transAxes, va="top", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
        lo_y, hi_y = np.nanquantile(y[ok], [0.005, 0.995])
        pad = 0.05 * (hi_y - lo_y + 1e-9)
        ax.set_ylim(lo_y - pad, hi_y + pad)
        ax.axhline(0, color="grey", lw=0.6, ls=":")
        ax.grid(alpha=0.2, lw=0.5)
    for ax in axes.flat[len(sig):]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel(xlabel + " (+1, log)")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper right", markerscale=4, frameon=False)
    fig.suptitle(f"Frameshift indels: signal vs. {xlabel}\n(black = binned median, band = IQR; y clipped to 0.5–99.5%)", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out_path, dpi=200, facecolor="white")
    plt.close(fig)
    print(f"  → {out_path}")


def rho_heatmap(tab, out_path, dist_order, title):
    piv = tab.pivot(index="signal", columns="distance", values="rho").reindex(columns=dist_order)
    piv = piv.loc[piv.abs().max(axis=1).sort_values(ascending=False).index]
    qpiv = tab.pivot(index="signal", columns="distance", values="q").reindex(index=piv.index, columns=dist_order)
    fig, ax = plt.subplots(figsize=(1.6 * len(dist_order) + 3, 0.28 * len(piv) + 1.5))
    v = np.nanmax(np.abs(piv.values))
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    ax.set_xticks(range(len(dist_order)), dist_order, rotation=20, ha="right")
    ax.set_yticks(range(len(piv)), [s.replace("D_BED_", "Δ ") for s in piv.index], fontsize=8)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            r, q = piv.values[i, j], qpiv.values[i, j]
            if np.isfinite(r):
                star = "***" if q < 1e-3 else "**" if q < 1e-2 else "*" if q < 0.05 else ""
                ax.text(j, i, f"{r:+.2f}{star}", ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, label="Spearman ρ", shrink=0.6)
    ax.set_title(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, facecolor="white")
    plt.close(fig)
    print(f"  → {out_path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", default=DEFAULT_VARIANTS, type=Path)
    ap.add_argument("--mane", default=DEFAULT_MANE, type=Path)
    ap.add_argument("--fasta", default=DEFAULT_FASTA, type=Path)
    ap.add_argument("--fai", default=DEFAULT_FAI, type=Path)
    ap.add_argument("--out", default=DEFAULT_OUT, type=Path)
    ap.add_argument("--max-size", type=int, default=None, help="keep only indels with |size| <= this (nt)")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    print("Loading variants …")
    df = pd.read_parquet(args.variants)
    df = df[(df.region_class == "CODING") & (df.indel_size.abs() % 3 != 0)].copy()
    print(f"  coding frameshift indels: {len(df)}")
    if args.max_size is not None:
        df = df[df.indel_size.abs() <= args.max_size].copy()
        print(f"  after |size| <= {args.max_size}: {len(df)}")

    print("Loading MANE + genome …")
    exons, cds = load_mane(args.mane)
    fasta = Fasta(args.fasta, args.fai)
    off = detect_convention(exons, cds, fasta)

    cache, recs = {}, []
    for row in df.itertuples(index=False):
        ts = row.transcript_set
        if isinstance(ts, str):
            ts = ast.literal_eval(ts)
        ts = [t for t in list(ts) if t in exons and t in cds]
        res = {"fail": "no_mane_cds"}
        for tx in ts:  # first transcript where the variant is a CDS frameshift
            if tx not in cache:
                try:
                    cache[tx] = Transcript(tx, exons, cds, fasta, off)
                except Exception as e:  # noqa: BLE001
                    cache[tx] = None
            if cache[tx] is None:
                continue
            res = analyse_variant(row, cache[tx])
            res["transcript"] = tx
            if res["fail"] is None:
                break
        recs.append(res)
    feat = pd.DataFrame(recs, index=df.index)
    print("  outcome:\n" + feat["fail"].fillna("OK").value_counts().to_string())
    full = pd.concat([df, feat], axis=1)
    ok = full[full["fail"].isna()].copy()
    for c in ["dist_ptc_mrna_nt", "dist_ptc_genomic_bp", "dist_ptc_codons", "ptc_exon_junctions_crossed", "rel_cds_pos"]:
        ok[c] = pd.to_numeric(ok[c], errors="coerce")
    ok["nmd_predicted"] = ok["nmd_predicted"].astype(bool)

    keep = ["chrom", "pos", "ref", "alt", "indel_size", "GeneSymbol", "label", "transcript", "strand"] + [
        c for c in feat.columns if c not in ("fail", "transcript", "strand")]
    ok[keep].to_csv(args.out / "frameshift_ptc_distances.csv", index=False)
    print(f"  per-variant table → {args.out/'frameshift_ptc_distances.csv'} ({len(ok)} rows)")
    print(ok[["dist_ptc_mrna_nt", "dist_ptc_genomic_bp", "ptc_exon_junctions_crossed"]].describe().round(1).to_string())
    print(f"  NMD-predicted: {ok.nmd_predicted.mean():.1%}; PTC within ±32 kb model window: {ok.ptc_in_window_32kb.mean():.1%}")

    # ── scatter grids ──
    scatter_grid(ok, "dist_ptc_mrna_nt", "variant→PTC distance, mRNA nt", args.out / "scatter_signals_vs_ptc_mrna_dist.png", PLOT_SIGNALS)
    scatter_grid(ok, "dist_ptc_genomic_bp", "variant→PTC distance, genomic bp", args.out / "scatter_signals_vs_ptc_genomic_dist.png", PLOT_SIGNALS)

    # ── correlation tables ──
    dist_cols = ["dist_ptc_mrna_nt", "dist_ptc_genomic_bp", "ptc_exon_junctions_crossed", "rel_cds_pos"]
    bed = [c for c in ok.columns if c.startswith("D_BED_")]
    summ = [c for c, _ in PLOT_SIGNALS if not c.startswith("D_BED_")] + ["MLM_KL_mean", "BW_z_mean_abs", "Composite_top", "Global_z_max_abs"]
    tab = spearman_table(ok, dist_cols, bed + [s for s in summ if s in ok.columns])
    tab["q"] = bh(tab["p"])
    tab.sort_values("p").to_csv(args.out / "spearman_bed_summary_vs_distance.csv", index=False)
    rho_heatmap(tab, args.out / "heatmap_rho_bed_summary.png", dist_cols,
                "Spearman ρ: signal vs. PTC distance (frameshift indels; BH * q<.05 ** <.01 *** <.001)")

    # partial correlation controlling for relative CDS position (distance is confounded with position in gene)
    from scipy.stats import rankdata
    def partial_rho(x, y, z):
        rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
        bx = np.polyfit(rz, rx, 1); by = np.polyfit(rz, ry, 1)
        return stats.pearsonr(rx - np.polyval(bx, rz), ry - np.polyval(by, rz))
    prow = []
    for s in bed + [s for s in summ if s in ok.columns]:
        d = ok[["dist_ptc_mrna_nt", "rel_cds_pos", s]].apply(pd.to_numeric, errors="coerce").dropna()
        if len(d) < 30 or d[s].nunique() < 3:
            continue
        r, p = partial_rho(d.dist_ptc_mrna_nt, d[s], d.rel_cds_pos)
        prow.append({"signal": s, "partial_rho_mrna_dist|rel_cds_pos": r, "p": p, "n": len(d)})
    pt = pd.DataFrame(prow); pt["q"] = bh(pt.p)
    pt.sort_values("p").to_csv(args.out / "partial_spearman_controlling_rel_cds_pos.csv", index=False)

    # all ~3.6k BigWig tracks: which tracks track PTC distance most?
    bw = [c for c in ok.columns if c.startswith("D_") and not c.startswith("D_BED_")]
    X = ok["dist_ptc_mrna_nt"].to_numpy(float)
    rx = rankdata(X)
    Y = ok[bw].apply(pd.to_numeric, errors="coerce")
    res = []
    for c in bw:
        y = Y[c].to_numpy(float)
        m = np.isfinite(y)
        if m.sum() < 30 or np.nanstd(y) == 0:
            continue
        r, p = stats.pearsonr(rankdata(X[m]), rankdata(y[m]))
        res.append((c, r, p, int(m.sum())))
    bwt = pd.DataFrame(res, columns=["track", "rho_mrna_dist", "p", "n"])
    bwt["q"] = bh(bwt.p)
    bwt = bwt.reindex(bwt.rho_mrna_dist.abs().sort_values(ascending=False).index)
    bwt.to_csv(args.out / "spearman_bigwig_tracks_vs_mrna_dist.csv", index=False)
    print(f"  BigWig tracks: {(bwt.q < 0.05).sum()}/{len(bwt)} with q<0.05; top 10:")
    print(bwt.head(10).to_string(index=False))

    # top BW tracks scatter
    top_bw = [(c, c[2:][:45]) for c in bwt.track.head(8)]
    scatter_grid(ok, "dist_ptc_mrna_nt", "variant→PTC distance, mRNA nt", args.out / "scatter_top_bigwig_vs_ptc_mrna_dist.png", top_bw)

    print("\nTop BED/summary associations (mRNA distance):")
    print(tab[tab.distance == "dist_ptc_mrna_nt"].sort_values("p").head(15)[["signal", "n", "rho", "q", "rho_vs_abs"]].round(4).to_string(index=False))
    print("\nPartial ρ (controlling relative CDS position), top 10:")
    print(pt.sort_values("p").head(10).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
