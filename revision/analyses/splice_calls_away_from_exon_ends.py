"""Specific splice/exon rule calls (tiers 0-3) that sit far from any annotated MANE splice junction.

Distance = bp from the SNV to the nearest internal MANE exon boundary (transcript ends excluded).
Calls more than 10 bp away are ones VEP would not flag as 'splice region'.
Writes revision/analyses/out/splice_calls_away_from_exon_ends.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "revision/analyses/out"
SPECIFIC = {"SPLICE_SITE_DESTROYED", "CRYPTIC_SPLICE_GAIN", "SPLICE_INDUCED_EXONIZATION",
            "SPLICE_INDUCED_INTRON_RETENTION", "EXON_SKIPPING_INDUCED", "CONSTITUTIVE_EXON_LOSS", "EXON_LOSS",
            "CODING_LOSS", "CRYPTIC_EXON_INCLUSION", "ABERRANT_EXON_INCLUSION", "INTRON_RETENTION",
            "RECIPROCAL_EXON_LOSS_INTRON_GAIN"}

mane = pd.read_parquet(ROOT / "gradio_app/data/MANE_processed.parquet")
ex = mane[mane.Feature == "exon"][["Chromosome", "Start", "End", "transcript_id"]].copy()
g = ex.groupby("transcript_id")
starts = ex.loc[ex.Start != g.Start.transform("min"), ["Chromosome", "Start"]].set_axis(["chrom", "p"], axis=1)
ends = ex.loc[ex.End != g.End.transform("max"), ["Chromosome", "End"]].set_axis(["chrom", "p"], axis=1)
bounds = {c: np.sort(v.p.unique()) for c, v in pd.concat([starts, ends]).groupby("chrom")}

s = pd.read_csv(OUT / "s4_snv_mechanism_assignments.csv")


def nearest(chrom, pos):
    a = bounds.get(chrom)
    if a is None:
        return np.nan
    i = np.searchsorted(a, pos)
    return min(abs(int(a[j]) - pos) for j in (i - 1, i) if 0 <= j < len(a))


s["bp_to_nearest_MANE_exon_end"] = [nearest(c, p) for c, p in zip(s.chrom, s.pos)]
s["rationale_mentions_splicing"] = s.FullRationale.str.contains("splic", case=False, na=False)
spec = s[s.NT_Mechanism.isin(SPECIFIC)]
print(f"specific splice/exon calls: {len(spec)}; within 3 bp of a MANE exon end: "
      f"{(spec.bp_to_nearest_MANE_exon_end <= 3).mean():.1%}")
far = spec[spec.bp_to_nearest_MANE_exon_end > 10]
print(f"more than 10 bp away: {len(far)} ({(far.label == 'Pathogenic').sum()} pathogenic); "
      f"rationale mentions splicing: {far.rationale_mentions_splicing.sum()}")
cols = ["#VariationID", "GeneSymbol", "chrom", "pos", "ref", "alt", "label", "NT_Mechanism", "NT_Trigger",
        "bp_to_nearest_MANE_exon_end", "rationale_mentions_splicing", "FullRationale"]
far[cols].to_csv(OUT / "splice_calls_away_from_exon_ends.csv", index=False)
