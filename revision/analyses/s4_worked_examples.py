"""Supp S4: worked examples of the rule layer, incl. multi-match/conflict cases, with judge verdicts."""
from common import *
from nt_mechanism_assignment import get_hypothesis_logic, assign_mechanisms_vectorized
a = pq.ParquetFile(str(SNP_ANNOT))
bed = [c for c in a.schema.names if c.startswith("D_BED_")]
df = a.read(columns=["#VariationID", "chrom", "pos", "ref", "alt", "label", "GeneSymbol", "FullRationale", "LLR", "MLM_Prior"] + bed).to_pandas()
df["label"] = harmonize_label(df["label"])
df = assign_mechanisms_vectorized(df, get_hypothesis_logic("snp"))
j = pd.read_csv(JUDGE_SNP, usecols=["#VariationID", "concordance", "explanation"])
df = df.merge(j, on="#VariationID", how="left")
df.to_csv(OUT / "s4_snv_mechanism_assignments.csv", index=False)
print(df.NT_Mechanism.value_counts().to_string()); print("multi-match rows:", (df.NT_Mechanism_Count > 1).sum(), "/", len(df))
print(pd.crosstab(df.NT_Mechanism, df.concordance).to_string())
def show(r, why):
    nz = {c.replace("D_BED_", ""): round(r[c], 3) for c in bed if abs(r[c]) >= 0.05}
    return (f"### {r.chrom}:{r.pos} {r.ref}>{r.alt} ({r.GeneSymbol}; ClinVar {r.label}; VCV{int(r['#VariationID'])})\n"
            f"- **Why shown:** {why}\n- **Δ elements with |Δ|≥0.05:** {nz}; LLR={r.LLR:.2f}; MLM_Prior={r.MLM_Prior:.2f}\n"
            f"- **All rules fired (priority order):** {r.NT_All_Mechanisms or '(none)'}\n- **Assigned (first match):** `{r.NT_Mechanism}` — {r.NT_Description}; trigger {r.NT_Trigger}\n"
            f"- **ClinVar rationale (excerpt):** {str(r.FullRationale)[:400]}\n- **Judge:** {r.concordance} — {str(r.explanation)[:300]}\n")
picks = []
def pick(mask, why, n=1, sort=None):
    sub = df[mask]; 
    if sort: sub = sub.sort_values(sort)
    for _, r in sub.head(n).iterrows(): picks.append(show(r, why))
pick((df.NT_Mechanism == "START_LOSS") & (df.concordance == "CONCORDANT"), "Tier-0 rule; single primary condition")
pick((df.NT_Mechanism == "SPLICE_SITE_DESTROYED") & (df.NT_Mechanism_Count >= 3), "Tier-0 rule wins over lower-tier exon/intron rules that also fired (conflict resolved by priority)", sort="pos")
pick((df.NT_Mechanism == "EXON_LOSS") & df.NT_All_Mechanisms.str.contains("CODING_LOSS", na=False), "two Tier-1 rules fire; tie broken by declaration order (EXON_LOSS before CODING_LOSS)")
pick((df.NT_Mechanism == "REGULATORY_CHANGE") & (df.concordance == "CONCORDANT"), "Tier-4 change-only rule (|Δ|≥0.08) with no structural loss")
pick((df.NT_Mechanism == "SEQUENCE_CONSTRAINED") & (df.label == "Pathogenic") & (df.concordance == "CONCORDANT"), "Tier-5 fallback: no BED rule fired; LLR≤-1 AND MLM_Prior≥0.3")
pick((df.NT_Mechanism == "UNCERTAIN_SIGNIFICANCE") & (df.label == "Pathogenic") & (df.concordance == "DISCORDANT"), "no rule fired on a pathogenic missense; honest miss")
pick((df.NT_Mechanism.isin(["SPLICE_SITE_DESTROYED", "EXON_LOSS"])) & (df.label == "Benign") & (df.concordance == "DISCORDANT"), "false structural call on a benign variant (discordant)")
(ROOT / "revision/supp/supp_S4_worked_examples.md").write_text("# Supplementary Note: worked examples of the deterministic rule layer\n\nAll Δ values are NTv3-650M (64 kb) Alt−Ref probabilities. Rules evaluated in tier order; primary conditions OR, secondary AND; first match assigned; all matches retained in `NT_All_Mechanisms`.\n\n" + "\n".join(picks))
print("\n".join(picks))
