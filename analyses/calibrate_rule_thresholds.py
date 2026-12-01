"""
calibrate_rule_thresholds.py
============================
Reproduce the numbers behind rule set v2 (nt_mechanism_assignment.py, section 1d).

    cd clinvar_pipeline && .venv/bin/python ../analyses/calibrate_rule_thresholds.py

Reads the ClinVar delta parquets (40,976 SNVs, 13,064 indels) and prints:
  1. Benign-SNV 99th percentile of |D_BED_x| per element (tier-4 noise floors)
  2. SNV sequence-model check (why v1 SEQUENCE_CONSTRAINED was removed)
  3. Indel coding context from REF_BED_ORF (frameshift / in-frame rules)
  4. BigWig sigmoid saturation per assay
  5. GTEx expression-loss thresholds against the benign-SNV distribution
  6. Per-mechanism primary assignments, v1 vs v2
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import nt_mechanism_assignment as nma  # noqa: E402

PIPE = HERE.parent / "clinvar_pipeline"
sys.path.insert(0, str(PIPE))
from config import PATHS  # noqa: E402  (pipeline data locations)
KEY = ["chrom", "pos", "ref", "alt"]


def _non_bw(path):
    return [c for c in pq.ParquetFile(path).schema_arrow.names if not c.startswith(("D_BW_", "REF_BW_"))]


def _with_gtex(df, path, meta):
    ids = meta[((meta.assay == "RNA-seq") & (meta.dataset == "gtex"))
               | meta.assay.str.contains("DNase")].file_id.astype(str)
    cols = [f"{p}_BW_{i}" for i in ids for p in ("D", "REF")]
    cols = [c for c in cols if c in set(pq.ParquetFile(path).schema_arrow.names)]
    bw = pd.read_parquet(path, columns=KEY + cols).drop_duplicates(KEY)
    return df.merge(bw, on=KEY, how="left")


def _log2or(p, b, P, B):
    return np.log2(((p + .5) * (B - b + .5)) / ((b + .5) * (P - p + .5)))


def noise_floors(snv):
    benign = snv[snv.y == 0]
    rows = {}
    for c in [c for c in snv.columns if c.startswith("D_BED_")]:
        p99 = benign[c].abs().quantile(0.99)
        rows[c[6:]] = dict(benign_p99=round(p99, 4), floor=max(0.08, float(np.ceil(p99 * 100) / 100)),
                           v2_floor=nma._NOISE_FLOOR.get(c[6:]))
    return pd.DataFrame(rows).T


def snv_mlm_check(snv):
    out = {}
    for c in ["LLR", "MLM_Prior", "MLM_logprob_delta", "MLM_KL_max"]:
        v = pd.to_numeric(snv[c], errors="coerce")
        ok = v.notna()
        a = roc_auc_score(snv.y[ok], v[ok])
        out[f"AUROC {c} (max of score, -score)"] = round(max(a, 1 - a), 3)
    for c in ["phyloP-100v", "phyloP-241m", "GPN-MSA", "CADD"]:
        if c in snv:
            out[f"Spearman LLR vs {c}"] = round(snv.LLR.corr(pd.to_numeric(snv[c], errors="coerce"), method="spearman"), 3)
    fires = (snv.LLR <= -1.0) & (snv.MLM_Prior >= 0.3)
    P, B = snv.y.sum(), (1 - snv.y).sum()
    p = int(snv.y[fires].sum())
    out["v1 SEQUENCE_CONSTRAINED fire rate"] = round(fires.mean(), 3)
    out["v1 SEQUENCE_CONSTRAINED fracP (background)"] = f"{snv.y[fires].mean():.3f} ({snv.y.mean():.3f})"
    out["v1 SEQUENCE_CONSTRAINED log2OR"] = round(_log2or(p, fires.sum() - p, P, B), 3)
    return pd.Series(out)


def indel_context(ind):
    size = ind.indel_size.abs()
    orf = ind.REF_BED_ORF >= 0.5
    rows = []
    for name, m in [("frameshift & ORF", (size % 3 != 0) & orf), ("in-frame & ORF", (size % 3 == 0) & (size > 0) & orf),
                    ("frameshift & not ORF", (size % 3 != 0) & ~orf)]:
        rows.append(dict(group=name, n=int(m.sum()), fracP=round(ind.y[m].mean(), 3)))
    return pd.DataFrame(rows)


def bw_saturation(path, meta):
    names = set(pq.ParquetFile(path).schema_arrow.names)
    m = meta.assign(file_id=meta.file_id.astype(str))
    m["group"] = np.where(m.assay == "Histone ChIP-seq", m.experiment_target, m.assay)
    rows = []
    for g, sub in m.groupby("group"):
        cols = [f"REF_BW_{i}" for i in sub.file_id if f"REF_BW_{i}" in names]
        if not cols:
            continue
        ref = pd.read_parquet(path, columns=cols).to_numpy(np.float32)
        rows.append(dict(assay=g, tracks=len(cols), frac_ref_saturated=round(float(np.nanmean(ref >= 1 - 1e-7)), 4),
                         rows_with_any_saturated=round(float(np.nanmean((ref >= 1 - 1e-7).any(axis=1))), 3)))
    return pd.DataFrame(rows)


def expression_check(snv):
    """GTEx RNA-coverage annotation: thresholds, and why it is not a standalone rule."""
    b = snv[snv.y == 0]
    out = {
        "benign EXPR_lfc_median p1": round(b.EXPR_lfc_median.quantile(0.01), 3),
        "benign EXPR_lfc_median p99": round(b.EXPR_lfc_median.quantile(0.99), 3),
    }
    effect = nma.rna_coverage_effect(snv)
    loss = effect != ""
    exonic = (snv[["D_BED_exon", "D_BED_always_on_exon", "D_BED_splice_donor", "D_BED_splice_acceptor",
                   "D_BED_intron"]].abs().max(axis=1) >= 0.1)
    out["RNA-coverage loss rate"] = round(loss.mean(), 4)
    out["RNA-coverage loss fracP (background)"] = f"{snv.y[loss].mean():.3f} ({snv.y.mean():.3f})"
    out["  ...with a BED exon/splice/intron change >= 0.1"] = f"{(loss & exonic).sum()} (fracP {snv.y[loss & exonic].mean():.3f})"
    out["  ...without one"] = f"{(loss & ~exonic).sum()} (fracP {snv.y[loss & ~exonic].mean():.3f})"
    out["Spearman EXPR_lfc_median vs D_BED_exon"] = round(snv.EXPR_lfc_median.corr(snv.D_BED_exon, method="spearman"), 3)
    return pd.Series(out)


def dnase_check(snv):
    """ACCESSIBILITY_* threshold: benign-SNV 99th percentile of |LFC_max_abs_DNase|."""
    x, b, nc = snv.LFC_max_abs_DNase, snv.y == 0, snv.REF_BED_ORF <= 0.5
    out = {"benign |LFC_max_abs_DNase| p99": round(x[b].abs().quantile(0.99), 3),
           "benign non-coding |LFC| p99": round(x[b & nc].abs().quantile(0.99), 3)}
    for lab, m in (("loss", x <= -1.1), ("gain", x >= 1.1)):
        f = m & nc
        out[f"non-coding {lab}, |LFC| >= 1.1: n, fracP (non-coding background)"] = (
            f"{int(f.sum())}, {snv.y[f].mean():.3f} ({snv.y[nc].mean():.3f})")
    return pd.Series(out)


def primary_table(df, vt):
    rows = []
    P, B = df.y.sum(), (1 - df.y).sum()
    for rs in ("v1", "v2"):
        a = nma.assign_mechanisms_vectorized(df.copy(), nma.get_hypothesis_logic(vt, rs))
        for mech, g in a.groupby("NT_Mechanism"):
            p = int(g.y.sum())
            rows.append(dict(ruleset=rs, mechanism=mech, n=len(g), fracP=round(g.y.mean(), 3),
                             log2OR=round(_log2or(p, len(g) - p, P, B), 2)))
    return pd.DataFrame(rows).pivot_table(index="mechanism", columns="ruleset", values=["n", "fracP", "log2OR"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snv", default=PATHS["snp_deltas"])
    ap.add_argument("--indel", default=PATHS["indel_deltas"])
    ap.add_argument("--meta", default=PATHS["tracks_metadata"])
    ap.add_argument("--ptc", default=HERE / "figures/ptc_distance/frameshift_ptc_distances.csv")
    args = ap.parse_args()
    pd.set_option("display.width", 200)
    pd.set_option("display.max_rows", 200)

    meta = pd.read_csv(args.meta)
    snv = _with_gtex(pd.read_parquet(args.snv, columns=_non_bw(args.snv)), args.snv, meta)
    ind = _with_gtex(pd.read_parquet(args.indel, columns=_non_bw(args.indel)), args.indel, meta)
    for df in (snv, ind):
        df["y"] = df["label"].astype(int)
        for c in [c for c in df.columns if c.startswith("D_BED_")]:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    nma.add_derived_features(snv, "snp", track_metadata=meta)
    ptc = args.ptc if Path(args.ptc).exists() else None
    nma.add_derived_features(ind, "indel", track_metadata=meta, ptc_table=ptc)

    print("\n1. Tier-4 noise floors (benign SNVs, n=%d)" % (snv.y == 0).sum())
    print(noise_floors(snv).to_string())
    print("\n2. SNV sequence-model features")
    print(snv_mlm_check(snv).to_string())
    print("\n3. Indel coding context (REF_BED_ORF >= 0.5)")
    print(indel_context(ind).to_string(index=False))
    print("\n4. BigWig saturation (stored sigmoid value == 1.0), SNV file")
    print(bw_saturation(args.snv, meta).to_string(index=False))
    print("\n5. GTEx expression features (SNVs)")
    print(expression_check(snv).to_string())
    print("\n5b. DNase accessibility threshold (SNVs)")
    print(dnase_check(snv).to_string())
    print("\n6a. Primary assignments, SNVs")
    print(primary_table(snv, "snp").to_string())
    print("\n6b. Primary assignments, indels" + ("" if ptc else " (no PTC table: NMD split off)"))
    print(primary_table(ind, "indel").to_string())


if __name__ == "__main__":
    main()
