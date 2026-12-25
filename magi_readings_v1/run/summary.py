"""Numbers for the data card, from the tables in out/. Prints them and writes out/rule_audit.csv, out/shortlist.csv, out/judge_agreement.csv."""
import pandas as pd, numpy as np
from sklearn.metrics import cohen_kappa_score
R = "/storage/users/ddofer/magi_readings_v1/out/"; REPO = "/opt/hpc/ddofer/magi-rebuttal/"
v = pd.read_parquet(R + "variants.parquet", columns=["key", "species", "gene", "value_source", "in_cohort", "in_vus", "in_panel", "in_mfass", "in_mpra", "in_tcga", "variant_type", "consequence", "hgvs", "clinvar_id", "clinvar_class", "stars",
                    "mechanism_v2", "tier_v2", "magi_score", "magi_line", "delta_psi", "mpra_effect", "read_group", "in_reading_scope", "has_reading", "reading_mechanism", "reading_strength", "reading_rule_check",
                    "reading", "reading_unusual_type", "reading_unusual", "reading_unsure", "reading_test", "reading_damage", "max_abs_element_delta"])
r = v[v.has_reading]
print("== coverage"); print("scored variants:", len(v), "| in reading scope:", int(v.in_reading_scope.sum()), "| with a reading:", len(r))
sets = {"paper cohort (human)": v.in_cohort & (v.species == "human"), "animals": v.species != "human", "near-exon VUS set": v.in_vus, "DNA-repair panel": v.in_panel, "  of which in tumours (TCGA)": v.in_panel & (v.in_tcga == True),
        "splice assay (MFASS)": v.in_mfass, "reporter assay (MPRA)": v.in_mpra, "ClinVar VUS or conflicting (any set)": v.clinvar_class.isin(["VUS", "conflicting"])}
print(pd.DataFrame({k: dict(scored=int(m.sum()), readings=int((m & v.has_reading).sum()), moderate_or_strong=int((m & v.reading_strength.isin(["moderate", "strong"])).sum()), flagged_unusual=int((m & (v.reading_unusual_type.fillna("") != "")).sum())) for k, m in sets.items()}).T.to_string())
print("\n== readings"); 
for c in ("reading_mechanism", "reading_strength", "reading_rule_check", "reading_unusual_type", "reading_test", "reading_damage"): print(c, r[c].replace("", "none").value_counts().to_dict())
print("words per reading: median", int(r.reading.str.split().str.len().median()), "| 90th pct", int(r.reading.str.split().str.len().quantile(.9)))

# rule audit: how often the reader agrees with each rule
a = r[r.tier_v2 >= 0].groupby(["tier_v2", "mechanism_v2"]).reading_rule_check.value_counts().unstack(fill_value=0)
a["n"] = a.sum(axis=1); a["agree_share"] = (a.get("agree", 0) / a.n).round(2); a["no_matching_change_share"] = ((a.get("rule_without_signal", 0) + a.get("disagree", 0)) / a.n).round(2)
a["rule_basis"] = np.where(a.index.get_level_values("mechanism_v2").isin(["FRAMESHIFT_NMD", "FRAMESHIFT_NMD_ESCAPE", "FRAMESHIFT", "INFRAME_INDEL"]), "allele length", "model outputs")
a = a.reset_index().sort_values(["tier_v2", "n"], ascending=[True, False]); a.to_csv(R + "rule_audit.csv", index=False)
print("\n== rule audit (rules with 100+ readings)"); print(a[a.n >= 100][["tier_v2", "mechanism_v2", "rule_basis", "n", "agree_share", "no_matching_change_share"]].to_string(index=False))
LEN = ["FRAMESHIFT_NMD", "FRAMESHIFT_NMD_ESCAPE", "FRAMESHIFT", "INFRAME_INDEL"]; q = r[r.tier_v2 >= 0].assign(basis=lambda x: np.where(x.mechanism_v2.isin(LEN), "allele length", "model outputs"))
print("agree share by tier and rule basis:"); print(q.groupby(["tier_v2", "basis"]).reading_rule_check.agg(n="size", agree=lambda x: round((x == "agree").mean(), 2)).to_string())
print("signal without a rule:", int((r.reading_rule_check == "signal_without_rule").sum()), "| of them moderate or strong with a named mechanism:", int(((r.reading_rule_check == "signal_without_rule") & (r.reading_mechanism != "none_seen")).sum()))

# shortlist for the lab: VUS or conflicting, strong or damage 4-5 on a model-output mechanism, or flagged unusual
vus = r.clinvar_class.isin(["VUS", "conflicting"])
s = r[vus & (r.reading_mechanism.isin(["splicing", "start_or_stop", "regulatory", "utr_or_polyA"])) & (r.reading_damage >= 4)].sort_values(["reading_damage", "max_abs_element_delta"], ascending=False)
s[["key", "gene", "hgvs", "consequence", "clinvar_id", "clinvar_class", "stars", "mechanism_v2", "tier_v2", "reading_mechanism", "reading_strength", "reading_damage", "reading", "reading_unusual", "reading_unsure", "reading_test", "value_source"]].to_csv(R + "shortlist.csv", index=False)
print("\n== lab shortlist (VUS or conflicting, damage 4-5, mechanism from model outputs):", len(s), "| genes:", s.gene.nunique(), "| by mechanism:", s.reading_mechanism.value_counts().to_dict(), "| by consequence:", s.consequence.str.replace("_variant| variant", "", regex=True).value_counts().head(6).to_dict())
print("VUS/conflicting readings:", int(vus.sum()), "| moderate or strong:", int((vus & r.reading_strength.isin(["moderate", "strong"])).sum()), "| named mechanism:", int((vus & (r.reading_mechanism != "none_seen")).sum()))
lc = r[r.reading_unusual_type == "label_conflict"]; print("label conflicts:", len(lc), lc.clinvar_class.value_counts().to_dict())

# lab assay, from the rules alone (the reader saw the measured value, so its fields are not a test against the assay)
m = v[v.in_mfass & v.delta_psi.notna()]; big = m.delta_psi <= -0.5; hit = m.tier_v2.isin([0, 1])
print("\n== splice assay (MFASS), rules only: scored", len(m), "| measured loss of exon inclusion >= 0.5:", int(big.sum()))
print("tier 0-1 rule fired on", int((big & hit).sum()), "of", int(big.sum()), "large losses and on", int((~big & hit).sum()), "of", int((~big).sum()), "others | share of tier 0-1 calls that are large losses:", round(big[hit].mean(), 2))
print("readings flagged assay_conflict:", r[r.delta_psi.notna()].reading_unusual_type.eq("assay_conflict").sum(), "(splice assay),", r[r.mpra_effect.notna()].reading_unusual_type.eq("assay_conflict").sum(), "(reporter assay)")

# judge
import json
j = pd.read_parquet(R + "verdicts.parquet"); rows = []
h = pd.read_csv(REPO + "rebuttal/MAGI_final_v3.3/supplementary/Supplementary_Table_S5_human_review.csv"); h["id"] = h.clinvar_variation_id.astype(str); h["kind"] = h.variant_class.map({"SNV": "snp", "indel": "indel"})
W = json.load(open(REPO + "rebuttal/manual_review/population_class_weights.json"))
jh = j.merge(h[["kind", "id", "variant_class", "stratum", "reviewer_call"]], on=["kind", "id"]); assert len(jh) == len(h)
b = lambda s: s.isin(["CONCORDANT", "PARTIAL"])
for k, vc in (("snp", "SNV"), ("indel", "indel")):
    x = j[j.kind == k]; y = jh[(jh.kind == k) & (jh.stratum == "judge-stratified")]; sup = jh[(jh.kind == k) & (jh.stratum != "judge-stratified")]
    rows.append(dict(variants=vc, pair="Opus vs Gemini", n=len(x), same=round((x.opus == x.gemini).mean(), 3), kappa=round(cohen_kappa_score(x.opus, x.gemini), 2), same_support=round((b(x.opus) == b(x.gemini)).mean(), 3)))
    for name, col in (("Opus vs reviewer", "opus"), ("Gemini vs reviewer", "gemini")):
        # the 75 were sampled by Gemini verdict: weight each Gemini class by its share of the cohort, as rebuttal/analyses/manual_review_agreement.py does
        rw = lambda f: round(sum(W[vc][c] * f(g) for c, g in y.groupby("gemini")), 3)
        rows.append(dict(variants=vc, pair=name, n=len(y), same=round((y[col] == y.reviewer_call).mean(), 3), kappa=round(cohen_kappa_score(y[col], y.reviewer_call), 2), same_support=round((b(y[col]) == b(y.reviewer_call)).mean(), 3),
                         same_reweighted=rw(lambda g: (g[col] == g.reviewer_call).mean()), same_support_reweighted=rw(lambda g: (b(g[col]) == b(g.reviewer_call)).mean())))
    print(f"\n{vc}: Opus {x.opus.value_counts(normalize=True).round(3).to_dict()} | Gemini {x.gemini.value_counts(normalize=True).round(3).to_dict()} | supports (concordant or partial): Opus {b(x.opus).mean():.3f}, Gemini {b(x.gemini).mean():.3f}")
sup = jh[jh.stratum != "judge-stratified"]; print("benign supplement (10): Opus same as reviewer", int((sup.opus == sup.reviewer_call).sum()), "| Gemini same as reviewer", int((sup.gemini == sup.reviewer_call).sum()))
J = pd.DataFrame(rows); J.to_csv(R + "judge_agreement.csv", index=False); print("\n== judge agreement (reviewer rows: the 75 judge-stratified variants)"); print(J.to_string(index=False))
