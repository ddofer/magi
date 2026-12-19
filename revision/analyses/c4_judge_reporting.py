"""C4: full reporting of the LLM-judge outputs (class table with Wilson CIs, by ClinVar label, PARTIAL by signal strength)."""
from common import *
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z*z/n; c = p + z*z/(2*n); h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)); return (c-h)/d, (c+h)/d
rows, byl, part = [], [], []
for vt, jp, ap in [("SNV", JUDGE_SNP, SNP_ANNOT), ("indel", JUDGE_INDEL, INDEL_ANNOT)]:
    j = pd.read_csv(jp)
    a = pq.ParquetFile(str(ap)).read(columns=["#VariationID", "chrom", "pos", "ref", "alt", "label", "GeneSymbol", "FullRationale", "gold_stars"]).to_pandas()
    a["label"] = harmonize_label(a["label"])
    m = j.merge(a, on="#VariationID", how="left")
    assert len(m) == len(j) and m.label.notna().all()
    n = len(m)
    for cls in ["CONCORDANT", "PARTIAL", "DISCORDANT", "NOT_APPLICABLE", "PARSE_ERROR"]:
        k = int((m.concordance == cls).sum()); lo, hi = wilson(k, n)
        rows.append(dict(variant_type=vt, class_=cls, n=k, pct=100*k/n, wilson95=f"[{100*lo:.1f}, {100*hi:.1f}]",
                         wilson95_low_pct=100*lo, wilson95_high_pct=100*hi))
    for nm, mask in [("CONCORDANT only", m.concordance == "CONCORDANT"), ("CONCORDANT+PARTIAL", m.concordance.isin(["CONCORDANT", "PARTIAL"]))]:
        k = int(mask.sum()); lo, hi = wilson(k, n)
        rows.append(dict(variant_type=vt, class_=nm, n=k, pct=100*k/n, wilson95=f"[{100*lo:.1f}, {100*hi:.1f}]",
                         wilson95_low_pct=100*lo, wilson95_high_pct=100*hi))
    ct = pd.crosstab(m.label, m.concordance, normalize="index").mul(100).round(1)
    ct["n"] = m.label.value_counts(); ct.insert(0, "variant_type", vt); byl.append(ct.reset_index())
    pc = pd.crosstab(m.loc[m.concordance == "PARTIAL", "signal_category"], m.loc[m.concordance == "PARTIAL", "label"])
    pc.insert(0, "variant_type", vt); part.append(pc.reset_index())
    print(vt, "parse_success:", m.parse_success.mean(), "| by judged signal strength:")
    print(pd.crosstab(m.signal_category, m.concordance, normalize="index").mul(100).round(1))
res = pd.DataFrame(rows); print(res.to_string(index=False)); res.to_csv(OUT / "c4_judge_class_table.csv", index=False)
byl = pd.concat(byl); print(byl.to_string(index=False)); byl.to_csv(OUT / "c4_concordance_by_clinvar_label.csv", index=False)
part = pd.concat(part); print(part.to_string(index=False)); part.to_csv(OUT / "c4_partial_by_signal_strength.csv", index=False)
