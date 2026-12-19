"""m4 / Fig 2d-e text numbers: consequence-stratified Mann-Whitney U + rank-biserial r (regex on ClinVar FullRationale, judged 9,786 cohort).
Whole-cohort per-element stats come from m4_fig2de_mwu_panels.py (fig2de_per_element_statistics.csv)."""
from common import *
from scipy import stats
bed = [c for c in pq.ParquetFile(str(SNP_ANNOT)).schema.names if c.startswith("D_BED_")]
def mwu_table(df, cols, tag):
    P = df.label == "Pathogenic"; rows = []
    for c in cols:
        a, b = df.loc[P, c].abs().dropna(), df.loc[~P, c].abs().dropna()
        u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        r = 2 * u / (len(a) * len(b)) - 1   # rank-biserial (= 2*AUC-1)
        t, pt = stats.ttest_ind(a, b, equal_var=False)
        rows.append(dict(stratum=tag, element=c.replace("D_BED_", ""), n_path=len(a), n_benign=len(b),
                         median_abs_path=a.median(), median_abs_benign=b.median(), mean_abs_path=a.mean(), mean_abs_benign=b.mean(),
                         MWU_p=p, rank_biserial_r=r, welch_p=pt, cohens_d=cohens_d(a, b)))
    t = pd.DataFrame(rows); t["bonferroni_sig"] = t.MWU_p < 0.05 / len(cols); return t
# consequence strata from ClinVar rationale text (same regex family as analyses/eda_consequence_score_distributions.ipynb)
ann = pq.ParquetFile(str(SNP_ANNOT)).read(columns=["chrom", "pos", "ref", "alt", "label", "FullRationale"] + bed).to_pandas()
ann["label"] = harmonize_label(ann["label"])
groups = {
 "Splicing": (r"splice|splicing|donor.?site|acceptor.?site|exon.?skip|aberrant.?splicing", ["D_BED_splice_donor", "D_BED_splice_acceptor", "D_BED_intron", "D_BED_exon"]),
 "Start-loss": (r"start.?loss|start.?codon|initiat|translation.?init", ["D_BED_start_codon", "D_BED_ORF"]),
 "Truncation/Stop": (r"truncat|stop.?gain|premature.?termin|nonsense", ["D_BED_stop_codon", "D_BED_ORF", "D_BED_exon"]),
 "Missense": (r"missense|amino.?acid.?substitut", ["D_BED_ORF", "D_BED_exon", "D_BED_enhancer_Tissue_specific", "D_BED_promoter_Tissue_specific"]),
 "Regulatory": (r"promot|enhancer|transcription.?factor|CTCF", ["D_BED_promoter_Tissue_specific", "D_BED_promoter_Tissue_invariant", "D_BED_enhancer_Tissue_specific", "D_BED_enhancer_Tissue_invariant", "D_BED_CTCF-bound"]),
}
strat = []
# within-consequence benign counts are tiny (start-loss: 2 benign), so the meaningful test is:
# pathogenic variants whose ClinVar rationale names a consequence  vs  ALL benign variants (the benign background)
benign_all = ann[ann.label == "Benign"]
for g, (rx, cols) in groups.items():
    pathg = ann[(ann.label == "Pathogenic") & ann.FullRationale.str.contains(rx, case=False, na=False, regex=True)]
    sub = pd.concat([pathg, benign_all])
    strat.append(mwu_table(sub, cols, f"{g}: pathogenic with rationale match (n={len(pathg)}) vs all benign (n={len(benign_all)})"))
strat = pd.concat(strat); strat.to_csv(OUT / "m4_consequence_stratified_stats.csv", index=False)
print(strat.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
