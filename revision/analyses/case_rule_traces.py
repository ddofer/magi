"""Apply the current rules (get_hypothesis_logic) to the saved deltas of the paper's case variants.

Inputs: analyses/paper_case_studies/<case>/variant_result.csv (MAT1A, ALOX15B, COL4A2),
the saved SNV assignment table (GLA), and revision/analyses/out/case_hook2_deltas.parquet (HOOK2, NTv3 run 2026-10-25).
Writes revision/analyses/out/case_rule_traces.csv.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "clinvar_pipeline/vendor"))
import nt_mechanism_assignment as m  # noqa: E402

OUT = ROOT / "revision/analyses/out"
cases = pd.read_csv(ROOT / "analyses/paper_case_studies/case_study_summary.csv").set_index("case_id")

frames = []
for case in ["mat1a_gly336arg", "alox15b_rs9895916", "col4a2_chr13_110492070_ga"]:
    df = pd.read_csv(ROOT / f"analyses/paper_case_studies/{case}/variant_result.csv")
    df["LLR"] = cases.loc[case, "LLR"]
    frames.append(df.assign(case=case, gene=cases.loc[case, "gene"], source="paper_case_studies"))
hook2 = OUT / "case_hook2_deltas.parquet"
if hook2.exists():
    frames.append(pd.read_parquet(hook2).assign(case="hook2_rs897804", gene="HOOK2", source="inference 2026-10-25"))
s4 = pd.read_csv(OUT / "s4_snv_mechanism_assignments.csv")
gla = s4[(s4.chrom == "chrX") & (s4.pos == 101398785)].drop(columns=[c for c in s4.columns if c.startswith("NT_")])
frames.append(gla.assign(case="gla_met267ile", gene="GLA", source="s4_snv_mechanism_assignments"))

rows = []
for df in frames:
    df = m.assign_mechanisms_vectorized(df.copy(), m.get_hypothesis_logic("snp"))
    r = df.iloc[0]
    big = {k[6:]: round(float(r[k]), 3) for k in df.columns if k.startswith("D_BED_") and abs(float(r[k])) >= 0.08}
    rows.append({"case": r["case"], "gene": r["gene"], "chrom": r["chrom"], "pos": r["pos"], "ref": r["ref"],
                 "alt": r["alt"], "primary": r["NT_Mechanism"], "tier": r["NT_Tier"], "trigger": r["NT_Trigger"],
                 "all_matches": r["NT_All_Mechanisms"], "n_matches": r["NT_Mechanism_Count"],
                 "bed_deltas_ge_0.08": big, "LLR": r.get("LLR"), "source": r["source"]})
pd.DataFrame(rows).to_csv(OUT / "case_rule_traces.csv", index=False)
print(pd.DataFrame(rows)[["gene", "primary", "tier", "trigger", "n_matches", "bed_deltas_ge_0.08"]].to_string())
