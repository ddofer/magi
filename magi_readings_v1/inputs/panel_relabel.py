"""Relabel the DNA-repair panel rows and write inputs/panel_labels.parquet.

The first build labelled panel rows without their reference values, so rules with a reference guard (the frameshift
rules among them) could not fire. This script fills the reference values from the cached panel model outputs, predicts
decay for the panel's frameshift indels with the same code that built the app's premature-stop table, and reruns rule
set v2 through the app's code path."""
import sys
from collections import namedtuple
from pathlib import Path
import numpy as np, pandas as pd

REPO = Path("/opt/hpc/ddofer/magi-rebuttal")
OUT = Path("/storage/users/ddofer/magi_readings_v1/inputs")
PANEL = Path("/storage/users/ddofer/magi_hackathon/hackathon/data/magi/variants.parquet")
MANE = Path("/opt/hpc/ddofer/magi_genome/LLM pipeline inputs/LLM pipeline inputs/MANE_processed.csv")
sys.path[:0] = [str(REPO / "gradio_app"), str(REPO / "analyses")]
import interpretation as I
import ptc_distance_vs_signal as P

Row = namedtuple("Row", "pos ref alt")
key = lambda d: "human:" + d.chrom.astype(str).str.replace("^chr", "", regex=True) + ":" + d.pos.astype(str) + ":" + d.ref + ":" + d.alt

exons, cds = P.load_mane(MANE)
fasta = P.Fasta(REPO / "gradio_app/data/hg38.fa", REPO / "gradio_app/data/hg38.fa.fai")
off = P.detect_convention(exons, cds, fasta)
by_chrom = {}
for tx, (chrom, _, segs) in cds.items():
    if tx in exons: by_chrom.setdefault(chrom.replace("chr", ""), []).append((segs[0][0], segs[-1][1], tx))
cache = {}

def decay(chrom, pos, ref, alt):
    """True/False for decay predicted/escape; None when the indel is not a frameshift inside a MANE coding sequence."""
    for lo, hi, tx in by_chrom.get(str(chrom).replace("chr", ""), []):
        if not lo - 1 <= pos <= hi: continue
        if tx not in cache:
            try: cache[tx] = P.Transcript(tx, exons, cds, fasta, off)
            except Exception: cache[tx] = None
        if cache[tx] is None: continue
        res = P.analyse_variant(Row(pos, ref, alt), cache[tx])
        if res["fail"] is None: return bool(res["nmd_predicted"])
    return None

# check: reproduce the app's table
old = I._ptc_table()
got = [decay(c, p, r, a) for c, p, r, a in zip(old.chrom, old.pos, old.ref, old.alt)]
found = np.array([g is not None for g in got]); same = np.array([g == t for g, t in zip(got, old.nmd_predicted)])
print(f"check on the app's table: found {found.sum()} of {len(old)}; same call on {same[found].mean():.4f} of those found")
assert found.mean() > 0.97 and same[found].mean() > 0.99

pv = pd.read_parquet(PANEL); pv["key"] = key(pv)
ref = pd.read_parquet(OUT / "cache_ref_bed.parquet").reindex(pv.key.to_numpy())
assert np.allclose(ref["D_BED_exon"].to_numpy(float), pv["D_BED_exon"].to_numpy(float), atol=1e-4, equal_nan=True)
for c in ref.columns:
    if c.startswith("REF_BED_"): pv[c] = ref[c].to_numpy()
size = pv.alt.str.len() - pv.ref.str.len(); fs = (size != 0) & (size.abs() % 3 != 0)
pv["decay"] = None
pv.loc[fs, "decay"] = [decay(c, p, r, a) for c, p, r, a in zip(pv.chrom[fs], pv.pos[fs], pv.ref[fs], pv.alt[fs])]
print(f"panel frameshift-length indels: {int(fs.sum())}; in a MANE coding sequence: {int(pv.decay.notna().sum())}; decay predicted: {int((pv.decay == True).sum())}, escape: {int((pv.decay == False).sum())}")

new = pv.loc[pv.decay.notna(), ["chrom", "pos", "ref", "alt"]].assign(nmd_predicted=pv.decay[pv.decay.notna()].astype(bool))
new["chrom"] = "chr" + new.chrom.astype(str).str.replace("^chr", "", regex=True)
table = pd.concat([old, new], ignore_index=True).drop_duplicates(["chrom", "pos", "ref", "alt"])
I._ptc_table = lambda: table
calls = I.assign_app_mechanisms(pv, human=True)
out = pd.DataFrame({"key": pv.key.to_numpy(), "mechanism_v2": calls["NT_Mechanism"].to_numpy(), "tier_v2": calls["NT_Tier"].to_numpy(),
                    "all_mechanisms_v2": calls["NT_All_Mechanisms"].to_numpy(), "rule_text_v2": calls["NT_Rule"].to_numpy(),
                    "frameshift_decay_predicted": pv.decay.to_numpy()})
out.to_parquet(OUT / "panel_labels.parquet", index=False)

v = pd.read_parquet(OUT / "variants.parquet", columns=["key", "value_source", "in_cohort", "mechanism_v2", "tier_v2", "variant_type"]).set_index("key")
o = out.set_index("key"); j = v.join(o, rsuffix="_new", how="inner"); p = j[j.value_source == "panel"]
print("panel rows relabelled:", len(p), "| label changed:", int((p.mechanism_v2 != p.mechanism_v2_new).sum()))
print("tier before (rows) x after (columns):"); print(pd.crosstab(p.tier_v2.fillna(-1), p.tier_v2_new.fillna(-1)).to_string())
print("largest changes:", (p.mechanism_v2 + " -> " + p.mechanism_v2_new)[p.mechanism_v2 != p.mechanism_v2_new].value_counts().head(12).to_dict())
c = j[j.value_source == "cohort"]   # variants in both the cohort and the panel: the cohort label is the reference
print(f"cohort/panel overlap: {len(c)}; panel label now equals the cohort label on {(c.mechanism_v2 == c.mechanism_v2_new).mean():.3f}")
