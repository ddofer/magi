"""Build the reader batches of one wave. One line per variant that has something to read; gene-grouped; about 50 per batch.
Usage: make_batches.py a|n|p   a: non-panel rows with a gene, and animals. n: human non-panel rows with no gene. p: DNA-repair panel rows.
Reads the table through table.py. Refuses to rebuild a wave that already has reader output."""
import os, re, sys, math, json, pandas as pd, numpy as np
R = "/storage/users/ddofer/magi_readings_v1/"
sys.path.insert(0, R + "run")
from table import load, F
G = R + "inputs/genes.parquet"
WAVE = sys.argv[1]
OUT = R + f"run/batches_{WAVE}/"
if os.path.isdir(OUT) and any(f.endswith(".out.jsonl") for f in os.listdir(OUT)): sys.exit(f"{OUT} already has reader output; not rebuilding")
TARGET, MAXB = 50, 60
REG = ("enhancer", "promoter", "CTCF", "polyA", "UTR", "ACCESSIB", "REGULATORY")

d, bed, nogene = load()
has = lambda c: c in d.columns
D = d[["D_BED_" + b for b in bed]].to_numpy(float)
Rf = d[["REF_BED_" + b for b in bed]].to_numpy(float)
gh = pd.read_parquet(G).set_index("gene").gene_header.to_dict() if os.path.exists(G) else {}

def csq(r):
    c = r.consequence_simple if has("consequence_simple") and pd.notna(r.consequence_simple) else r.consequence
    c = "unknown" if pd.isna(c) or c in (".", "") else str(c).replace("_", " ").replace(" variant", "")
    if c == "LoF": c = ("frameshift" if r.in_frame is False else "inframe indel") if r.variant_type != "SNV" else "nonsense or splice (annotated loss of function)"
    if pd.notna(r.hgvs): c += " " + re.sub(r"^.*:", "", str(r.hgvs))[:44]
    e = r.exon_distance   # signed in the VUS and splice-assay sets (+ intron side), unsigned in the panel; not meaningful for the reporter-assay set
    if pd.notna(e) and abs(e) <= 2000 and r.value_source in ("vus", "mfass", "panel"):
        e = int(e); c += ", " + ("at the exon edge" if e == 0 else f"{abs(e)} bases from an exon edge" if r.value_source == "panel" else f"{abs(e)} bases into the intron" if e > 0 else f"{abs(e)} bases inside the exon")
    return c

def label(r):
    if r.species != "human":
        return f"OMIA causal variant ({r.species})" + (f": {str(r.omia_phenotype)[:70]}" if pd.notna(r.omia_phenotype) else "")
    if pd.notna(r.clinvar_id) and r.clinvar_class != "none":
        s = f"ClinVar: {r.clinvar_class}" + (f", {int(r.stars)} star" if pd.notna(r.stars) else "")
    elif r.clinvar_class in ("Benign", "Pathogenic"):
        s = f"benchmark {r.clinvar_class.lower()}, not a ClinVar record"
    else:
        s = "not in ClinVar"
    if r.in_tcga is True and pd.notna(r.tcga_samples):
        s += f"; TCGA: {int(r.tcga_samples)} tumour" + ("s" if r.tcga_samples > 1 else "") + (f" ({str(r.tcga_cohorts)[:40]})" if pd.notna(r.tcga_cohorts) else "")
    return s

def line(i, r):
    dv, rv = D[i], Rf[i]
    order = [j for j in np.argsort(-np.nan_to_num(np.abs(dv))) if abs(dv[j]) >= 0.05][:6]
    ch = "; ".join(f"{bed[j]} {dv[j]:+.2f}" + (f" (ref {rv[j]:.2f})" if not np.isnan(rv[j]) else "") for j in order) or "none at or above 0.05"
    typ = "SNV" if r.variant_type == "SNV" else f"{r.variant_type}" + (f" {abs(int(r.indel_size))}bp" if pd.notna(r.indel_size) else "")
    rule = f"{r.mechanism_v2} (tier {int(r.tier_v2)})" if r.tier_v2 >= 0 else "none"
    p = [typ, "csq: " + csq(r), "label: " + label(r), "rule: " + rule]
    if pd.notna(r.frameshift_decay_predicted): p.append("decay: " + ("predicted" if r.frameshift_decay_predicted else "escape"))
    p.append("changes: " + ch)
    if pd.notna(r.delta_psi): p.append(f"assay: exon inclusion change {r.delta_psi:+.2f}")
    if pd.notna(r.mpra_effect): p.append(f"assay: reporter expression change {r.mpra_effect:+.2f}")
    top = bed[order[0]] if order else ""
    if any(k in top or k in str(r.mechanism_v2) for k in REG):
        t = r.tracks_line if has("tracks_line") else r.top_tracks
        if pd.notna(t) and str(t).strip():
            t = re.sub(r"^tracks[^:]*:\s*", "", str(t)); names = [re.sub(r":[-+]?[\d.]+$", lambda m: " up" if not m.group(0).startswith(":-") else " down", x.strip()).replace(" | ", ", ") for x in t.split(";")]
            names = list(dict.fromkeys(n for n in names if " " in n.rsplit(" ", 1)[0] and n.rsplit(" ", 1)[0] not in bed))[:3]   # drop bare accessions, element names and repeats
            if names: p.append("tracks: " + "; ".join(names))
    if pd.notna(r.LLR): p.append(f"LLR {r.LLR:+.2f}")
    if pd.notna(r.magi_score): p.append(f"score {r.magi_score:.0f}")
    return " | ".join(p)

d["_i"] = np.arange(len(d))
d["wave"] = np.where(d.value_source == "panel", "p", np.where(nogene, "n", "a"))
d["grp"] = d.gene.where(d.gene.notna(), d.species + ":chr" + d.chrom.astype(str))
rd = d[d.to_read & (d.wave == WAVE)]
nosig = d[(~d.to_read) & (d.read_group < 9)].groupby("grp").size().to_dict()
os.makedirs(OUT, exist_ok=True)
for f in os.listdir(OUT): os.remove(OUT + f)
man = []
for wave, w in rd.groupby("wave"):
    parts = []   # (grp, part label, frame)
    gpos = w.groupby("grp").agg(c=("chrom", "first"), p=("pos", "min"), n=("pos", "size")).sort_values(["c", "p"])
    for g, info in gpos.iterrows():
        s = w[w.grp == g].sort_values("pos"); k = math.ceil(len(s) / TARGET) if len(s) > MAXB else 1
        for j, idx in enumerate(np.array_split(np.arange(len(s)), k)):
            parts.append((g, f"{j+1} of {k}", s.iloc[idx]))
    batches, cur, n = [], [], 0
    for prt in parts:
        if cur and n + len(prt[2]) > MAXB: batches.append(cur); cur, n = [], 0
        cur.append(prt); n += len(prt[2])
    if cur: batches.append(cur)
    for b, prts in enumerate(batches):
        name = f"{wave}{b:04d}"; out, mp, k = [], [], 0
        for g, part, s in prts:
            hdr = f"# {g} | part {part}" + (f" | {gh[g]}" if g in gh else "")
            if part.startswith("1 of") and nosig.get(g): hdr += f" | not listed, no change seen: {nosig[g]}"
            out.append(hdr)
            for _, r in s.iterrows():
                k += 1; vid = f"v{k:02d}"; out.append(f"id={vid} | " + line(r._i, r)); mp.append((vid, r.key))
        open(OUT + name + ".in.txt", "w").write("\n".join(out) + "\n")
        pd.DataFrame(mp, columns=["id", "key"]).to_csv(OUT + name + ".map.tsv", sep="\t", index=False)
        allr = pd.concat([s for _, _, s in prts])
        man.append(dict(batch=name, wave=wave, n=k, parts=len(prts), panel=int((allr.value_source == "panel").sum()), cohort=int((allr.value_source == "cohort").sum()),
                        vus=int((allr.value_source == "vus").sum()), mfass=int((allr.value_source == "mfass").sum()), mpra=int((allr.value_source == "mpra").sum()),
                        animals=int((allr.species != "human").sum()), decay=int(allr.frameshift_decay_predicted.notna().sum()), tcga=int((allr.in_tcga == True).sum()),
                        g5=int((allr.read_group == 5).sum()), chars=sum(len(x) for x in out)))
m = pd.DataFrame(man); m.to_csv(R + f"run/manifest_{WAVE}.csv", index=False)
print("source table:", os.path.basename(F), "| to read:", int(d.to_read.sum()), "| by read group:", d[d.to_read].read_group.value_counts().sort_index().to_dict())
print("all waves:", d[d.to_read].wave.value_counts().to_dict(), "| code-written (in read groups, nothing to read):", int(((~d.to_read) & (d.read_group < 9)).sum()))
print(m.groupby("wave").agg(batches=("n", "size"), variants=("n", "sum"), median_n=("n", "median"), min_n=("n", "min"), max_n=("n", "max"), median_chars=("chars", "median")).to_string())
