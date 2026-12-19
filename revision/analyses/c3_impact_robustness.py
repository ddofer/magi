"""C3: is the MAGI impact score AUC inflated by fitting the benign background on the evaluation set?
Conditions: (a) published in-sample; (b) 5-fold locus-grouped cross-fit (gene symbol, else 1-Mb bin);
(c) random 5-fold cross-fit; (d) label-free background = all variants; (e) MAD-robust benign background;
(f) label-free background = gnomAD-common (AF>=1%) variants; (g) temporal split on ClinVar LastEvaluated."""
from common import *
from sklearn.model_selection import GroupKFold, KFold

snp, bed, bw = load_deltas(SNP_DELTAS)
ind, _, _ = load_deltas(INDEL_DELTAS)
if "variant_id" in ind.columns: ind["#VariationID"] = ind["variant_id"]
cols = bed + bw
vs = load_variant_summary_grch38()
vs_snv = vs[vs.Type == "single nucleotide variant"].copy()
vs_snv["pos"] = pd.to_numeric(vs_snv.PositionVCF, errors="coerce")
vs_snv = vs_snv.dropna(subset=["pos"]).drop_duplicates(["Chromosome", "pos", "ReferenceAlleleVCF", "AlternateAlleleVCF"])
vs_snv["chrom"] = "chr" + vs_snv.Chromosome.astype(str); vs_snv["pos"] = vs_snv.pos.astype(int)
snp = snp.merge(vs_snv[["chrom", "pos", "ReferenceAlleleVCF", "AlternateAlleleVCF", "GeneSymbol", "LastEvaluated", "VariationID"]]
                .rename(columns={"ReferenceAlleleVCF": "ref", "AlternateAlleleVCF": "alt"}), on=["chrom", "pos", "ref", "alt"], how="left")
snp["#VariationID"] = snp.VariationID
vs_id = vs.drop_duplicates("VariationID").set_index("VariationID")
ind["GeneSymbol"] = ind["#VariationID"].map(vs_id.GeneSymbol); ind["LastEvaluated"] = ind["#VariationID"].map(vs_id.LastEvaluated)
print("SNV mapped to ClinVar:", snp.VariationID.notna().sum(), "/", len(snp), "| indel gene mapped:", ind.GeneSymbol.notna().sum(), "/", len(ind))

af = pd.concat([pd.read_csv(AF_SNP), pd.read_csv(AF_INDEL)])
af["gnomADe_AF"] = pd.to_numeric(af.gnomADe_AF.replace("-", np.nan), errors="coerce")
af = af.drop_duplicates(["chrom", "pos", "ref", "alt"])[["chrom", "pos", "ref", "alt", "gnomADe_AF"]]

def locus_group(df):
    g = df.GeneSymbol.astype(str).where(df.GeneSymbol.notna(), None)
    binned = df.chrom.astype(str) + ":" + (df.pos // 1_000_000).astype(str)
    return g.fillna(binned)

rows = []
def rec(cohort, cond, y, s, extra=""):
    a, lo, hi, n = auc_ci(y, s)
    d = cohens_d(s[y == 1], s[y == 0])
    rows.append(dict(cohort=cohort, condition=cond, AUC=round(a, 3), CI95=f"[{lo:.3f}, {hi:.3f}]", cohens_d=round(d, 3), n=n, note=extra))
    print(f"{cohort:6s} | {cond:55s} AUC={a:.3f} [{lo:.3f},{hi:.3f}] d={d:.2f} n={n} {extra}")

def run(cohort, df, per_type_groups):
    M = df[cols].values.astype(np.float64)
    y = (df.label == "Pathogenic").astype(int).values
    ben = (df.label == "Benign").values
    types = df.variant_type.values if per_type_groups else np.array(["all"] * len(df))
    def score_with(fitmask_fn, robust=False):
        s = np.full(len(df), np.nan)
        for t in np.unique(types):
            idx = types == t
            fm = fitmask_fn(idx)
            if fm.sum() < 10: fm = fitmask_fn(np.ones(len(df), bool)) & ben
            mu, sg = fit_bg(M, fm, robust); s[idx] = z_sum_log(M[idx], mu, sg)
        return s
    # (a) published: benign of same type, in-sample
    s = score_with(lambda idx: idx & ben); rec(cohort, "(a) published: benign background, in-sample", y, s)
    # (d) all variants regardless of label
    s = score_with(lambda idx: idx); rec(cohort, "(d) label-free background: all variants", y, s)
    # (e) robust MAD
    s = score_with(lambda idx: idx & ben, robust=True); rec(cohort, "(e) benign background, median/MAD", y, s)
    # (f) gnomAD common
    common = df.merge(af, on=["chrom", "pos", "ref", "alt"], how="left").gnomADe_AF.fillna(0).values >= 0.01
    s = score_with(lambda idx: idx & common); rec(cohort, "(f) label-free background: gnomAD AF>=1% variants", y, s, f"n_bg={int(common.sum())}")
    # (b)/(c) cross-fit
    for nm, splitter, groups in [("(b) 5-fold locus-grouped cross-fit (gene / 1-Mb bin)", GroupKFold(5), locus_group(df).values),
                                 ("(c) 5-fold random cross-fit", KFold(5, shuffle=True, random_state=0), None)]:
        s = np.full(len(df), np.nan)
        for tr, te in splitter.split(M, y, groups):
            trm = np.zeros(len(df), bool); trm[tr] = True
            for t in np.unique(types):
                idx = types == t; fm = trm & idx & ben
                if fm.sum() < 10: fm = trm & ben
                mu, sg = fit_bg(M, fm); tei = te[idx[te]]; s[tei] = z_sum_log(M[tei], mu, sg)
        rec(cohort, nm, y, s, "held-out folds only")
    # (g) temporal
    le = pd.to_datetime(df.LastEvaluated)
    cut = pd.Timestamp("2024-01-01")
    old, new = (le < cut).values, (le >= cut).values
    if new.sum() > 100 and (ben & old).sum() > 100:
        s = score_with(lambda idx: idx & ben & old)
        rec(cohort, f"(g) temporal: background=benign LastEvaluated<{cut.date()}, test=>= {cut.date()}", y[new], s[new], f"n_bg={(ben&old).sum()}")
        rec(cohort, "(g') temporal: same background, test=pre-cutoff (reference)", y[old], s[old])

run("SNV", snp, False)
run("indel", ind, True)
both = pd.concat([snp, ind], ignore_index=True); run("all", both, True)
pd.DataFrame(rows).to_csv(OUT / "c3_impact_robustness.csv", index=False)
