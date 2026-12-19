"""C1: MAGI impact score vs existing predictors, same variants. MAGI is not a classifier; this is context, not a benchmark claim."""
from common import *
snp, bed, bw = load_deltas(SNP_DELTAS, extra=BASELINES)
ann = pq.ParquetFile(str(SNP_ANNOT)).read(columns=["chrom", "pos", "ref", "alt"]).to_pandas()
ben = (snp.label == "Benign").values
snp["MAGI_Global_z_sum_log"] = score_benign_per_type(snp, bed + bw)
snp["MAGI_BED_sum_log"] = z_sum_log(snp[bed].values, *fit_bg(snp[bed].values, ben))
snp["MAGI_BW_sum_log"] = z_sum_log(snp[bw].values, *fit_bg(snp[bw].values, ben))
snp["MAGI_LLR_neg"] = -snp["LLR"]
snp["in_judged_cohort"] = snp.merge(ann.assign(_j=1), on=["chrom", "pos", "ref", "alt"], how="left")["_j"].fillna(0).values == 1
y = (snp.label == "Pathogenic").astype(int).values
rows = []
scores = {"MAGI impact score (Global_z_sum_log)": "MAGI_Global_z_sum_log", "MAGI BED-only sum log|z|": "MAGI_BED_sum_log",
          "MAGI BigWig-only sum log|z|": "MAGI_BW_sum_log", "NTv3 -LLR (MAGI sequence branch)": "MAGI_LLR_neg",
          "CADD (PHRED)": "CADD", "phyloP-100v": "phyloP-100v", "phyloP-241m": "phyloP-241m", "phastCons-100v": "phastCons-100v",
          "GPN-MSA (-LLR)": "GPN-MSA", "ESM-1b (-LLR)": "ESM-1b", "NT v2 (-LLR, SongLab)": "NT", "HyenaDNA (-LLR)": "HyenaDNA"}
flip = set(BASELINES)  # SongLab benchmark stores every external score negated (lower = more pathogenic)
for cohort, m in [("all 40,976 SNVs", np.ones(len(snp), bool)), ("9,786 judged SNVs", snp.in_judged_cohort.values)]:
    for nm, col in scores.items():
        s = snp[col].values.astype(float); s = -s if col in flip else s
        a, lo, hi, n = auc_ci(y[m], s[m], n_boot=200)
        rows.append(dict(cohort=cohort, score=nm, AUC=round(a, 3), CI95=f"[{lo:.3f}, {hi:.3f}]", n=n,
                         orientation="higher=pathogenic" if col not in flip else "SongLab sign convention flipped (higher=pathogenic)"))
res = pd.DataFrame(rows); res.to_csv(OUT / "c1_tool_auc.csv", index=False); print(res.to_string(index=False))
