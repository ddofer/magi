"""C5: operational definition of population-tolerated high-impact variants; what the quadrant actually contains."""
from common import *
snp, bed, bw = load_deltas(SNP_DELTAS); ind, _, _ = load_deltas(INDEL_DELTAS)
df = pd.concat([snp, ind], ignore_index=True)
df["MAGI"] = score_benign_per_type(df, bed + bw)
af = pd.concat([pd.read_csv(AF_SNP), pd.read_csv(AF_INDEL)])
anc = [c for c in af.columns if c.startswith("gnomADe_") and c.endswith("_AF") and c != "gnomADe_AF"]
for c in ["gnomADe_AF"] + anc: af[c] = pd.to_numeric(af[c].replace("-", np.nan), errors="coerce")
af["popmax_AF"] = af[anc].max(axis=1)
af = af.drop_duplicates(["chrom", "pos", "ref", "alt"])
df = df.merge(af[["chrom", "pos", "ref", "alt", "#VariationID", "gnomADe_AF", "popmax_AF"]], on=["chrom", "pos", "ref", "alt"], how="left")
vs = load_variant_summary_grch38().drop_duplicates("VariationID").set_index("VariationID")
df["GeneSymbol"] = df["#VariationID"].map(vs.GeneSymbol); df["ClinSig"] = df["#VariationID"].map(vs.ClinicalSignificance)
thr = df.loc[df.label == "Pathogenic", "MAGI"].median()
print(f"median pathogenic MAGI = {thr:.1f}; with AF: {df.gnomADe_AF.notna().sum()} / {len(df)}")
rows = []
for afcol in ["gnomADe_AF", "popmax_AF"]:
    for cut in [0.01, 0.001]:
        hi = df.MAGI > thr; com = df[afcol] >= cut; rare = df[afcol] < 1e-4
        for nm, m in [(f"high MAGI & {afcol}>={cut}", hi & com), (f"low MAGI & {afcol}>={cut}", ~hi & com),
                      (f"high MAGI & {afcol}<1e-4", hi & rare & df[afcol].notna())]:
            ct = df[m].groupby(["label", "variant_type"]).size()
            rows.append(dict(set=nm, n=int(m.sum()), pathogenic=int((df[m].label == "Pathogenic").sum()),
                             benign=int((df[m].label == "Benign").sum()), by_type=ct.to_dict()))
res = pd.DataFrame(rows); print(res.to_string(index=False)); res.to_csv(OUT / "c5_quadrant_counts.csv", index=False)
ex = df[(df.MAGI > thr) & (df.popmax_AF >= 0.001)].sort_values("MAGI", ascending=False)
ex[["chrom", "pos", "ref", "alt", "variant_type", "label", "ClinSig", "GeneSymbol", "MAGI", "gnomADe_AF", "popmax_AF", "#VariationID"]].to_csv(OUT / "c5_high_impact_common_variants.csv", index=False)
print("\nPathogenic-labelled members (popmax>=0.1%):")
print(ex[ex.label == "Pathogenic"][["chrom", "pos", "ref", "alt", "variant_type", "GeneSymbol", "ClinSig", "MAGI", "gnomADe_AF", "popmax_AF"]].to_string(index=False))
# depletion: fraction high-MAGI by AF bin
df["af_bin"] = pd.cut(df.gnomADe_AF, [0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0], include_lowest=True)
dep = df.dropna(subset=["af_bin"]).groupby("af_bin", observed=True).agg(n=("MAGI", "size"), frac_high=("MAGI", lambda x: (x > thr).mean()), frac_path=("label", lambda x: (x == "Pathogenic").mean()))
print(dep); dep.to_csv(OUT / "c5_depletion_by_af.csv")
