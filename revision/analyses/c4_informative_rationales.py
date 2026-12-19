"""Reader check: how much of the concordance comes from 'both uninformative -> concordant by default'?
Restricts to variants whose rationale names a mechanism (judge's rationale_mechanism field not frequency/unspecified)."""
from common import *
rows = []
for vt, jp, ap in [("SNV", JUDGE_SNP, SNP_ANNOT), ("indel", JUDGE_INDEL, INDEL_ANNOT)]:
    j = pd.read_csv(jp, usecols=["#VariationID", "concordance", "rationale_mechanism"])
    a = pq.ParquetFile(str(ap)).read(columns=["#VariationID", "label"]).to_pandas(); a["label"] = harmonize_label(a["label"])
    m = j.merge(a, on="#VariationID"); rm = m.rationale_mechanism.fillna("").str.lower()
    m["uninformative"] = rm.str.contains("unspecified|no mechanism|not specified|frequency|publication reference|none") | (rm.str.len() == 0)
    inf = m[~m.uninformative]
    rows.append(dict(variant_class=vt, n_all=len(m), n_uninformative_rationale=int(m.uninformative.sum()),
                     concordant_all_pct=round(100 * (m.concordance == "CONCORDANT").mean(), 1), CorP_all_pct=round(100 * m.concordance.isin(["CONCORDANT", "PARTIAL"]).mean(), 1),
                     n_informative=len(inf), concordant_informative_pct=round(100 * (inf.concordance == "CONCORDANT").mean(), 1), CorP_informative_pct=round(100 * inf.concordance.isin(["CONCORDANT", "PARTIAL"]).mean(), 1),
                     uninformative_among_concordant_pct=round(100 * m[m.concordance == "CONCORDANT"].uninformative.mean(), 1)))
res = pd.DataFrame(rows); print(res.to_string(index=False)); res.to_csv(OUT / "c4_informative_rationales.csv", index=False)
