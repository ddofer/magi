"""Composition of the blinded review sample vs the full rationale cohort. Output: out/sample_composition.csv + printed table.
Answers: what does the sample cover, is it representative, what result to expect."""
from common import *
key = pd.read_csv(ROOT / "revision/manual_review/judge_labels.csv")
def load(vt, jp, ap):
    j = pd.read_csv(jp, usecols=["#VariationID", "concordance", "signal_category"])
    cols = ["#VariationID", "label", "GeneSymbol", "gold_stars", "FullRationale", "region_class"] + (["variant_type", "indel_size"] if vt == "indel" else [])
    a = pq.ParquetFile(str(ap)).read(columns=cols).to_pandas().loc[:, lambda d: ~d.columns.duplicated()]
    a["label"] = harmonize_label(a["label"]); m = j.merge(a, on="#VariationID"); m["variant_class"] = vt
    r = m.FullRationale.str.lower().fillna("")
    m["missense"] = r.str.contains("missense|amino acid|substitut"); m["splice"] = r.str.contains(r"splice|splicing"); m["truncating"] = r.str.contains(r"frameshift|truncat|nonsense|premature")
    m["start_loss"] = r.str.contains(r"initiat|start codon"); m["freq_only"] = r.str.contains("frequency") & ~(m.missense | m.splice | m.truncating)
    m["vus_in_text"] = r.str.contains("uncertain significance"); m["rationale_len"] = m.FullRationale.str.len()
    if vt == "indel": m["frameshift_size"] = (m.indel_size.abs() % 3 != 0)
    return m
snv = load("SNV", JUDGE_SNP, SNP_ANNOT); ind = load("indel", JUDGE_INDEL, INDEL_ANNOT)
allc = pd.concat([snv, ind]); allc["in_sample"] = allc["#VariationID"].isin(key["#VariationID"])
allc = allc.merge(key[["#VariationID", "stratum"]], on="#VariationID", how="left")
feats = ["label", "gold_stars", "signal_category", "region_class", "missense", "splice", "truncating", "start_loss", "freq_only", "vus_in_text"]
rows = []
for vt in ["SNV", "indel"]:
    c = allc[allc.variant_class == vt]; s = c[c.in_sample]
    for f in feats + (["frameshift_size"] if vt == "indel" else []):
        for val in sorted(c[f].dropna().unique(), key=str):
            if c[f].dtype == bool and val is False: continue
            rows.append(dict(variant_class=vt, feature=f, value=val, cohort_pct=round(100 * (c[f] == val).mean(), 1), sample_pct=round(100 * (s[f] == val).mean(), 1), sample_n=int((s[f] == val).sum())))
    rows.append(dict(variant_class=vt, feature="rationale_len_median", value="chars", cohort_pct=c.rationale_len.median(), sample_pct=s.rationale_len.median(), sample_n=len(s)))
    rows.append(dict(variant_class=vt, feature="unique_genes", value="n", cohort_pct=c.GeneSymbol.nunique(), sample_pct=s.GeneSymbol.nunique(), sample_n=len(s)))
res = pd.DataFrame(rows); res.to_csv(OUT / "sample_composition.csv", index=False)
print(res.to_string(index=False))
print("\nClinVar VUS in sample (benchmark label is P/B only; VUS mentioned in rationale text):", int(allc[allc.in_sample].vus_in_text.sum()))
print("genes with >1 sample variant:", allc[allc.in_sample].GeneSymbol.value_counts().loc[lambda x: x > 1].to_dict())
