#!/usr/bin/env python3
"""Build the MAGI reading-pass feature table: one row per unique scored variant.

Reads the five scored sources, recomputes the v2 (and v1) rule labels through the
app rule path for all of them, joins annotations, and writes
inputs/variants.parquet plus inputs/BUILD_REPORT.md.

Run: /opt/hpc/ddofer/magi-rebuttal/.venv/bin/python -I build_features.py
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

R = Path("/opt/hpc/ddofer/magi-rebuttal")
OUT = Path("/storage/users/ddofer/magi_readings_v1/inputs")
E = R / "rebuttal/experiments_20261028_validation"
PANEL = Path("/storage/users/ddofer/magi_hackathon/hackathon")
CLINVAR = Path("/storage/data/references_and_sources/clinvar/2026-10-31_ucsc/derived_ucsc20261031_v2/clinvar_main.tsv.gz")

sys.path.insert(0, str(R / "gradio_app"))
import interpretation as I  # noqa: E402

V = I._PAPER_RULES
OUT.mkdir(parents=True, exist_ok=True)
report = []
checks = []


def log(msg):
    print(msg, flush=True)
    report.append(msg)


BED = ["protein_coding_gene", "lncRNA", "exon", "intron", "splice_donor", "splice_acceptor",
       "CTCF-bound", "polyA_signal", "enhancer_Tissue_specific", "enhancer_Tissue_invariant",
       "promoter_Tissue_specific", "promoter_Tissue_invariant", "5UTR+", "5UTR-", "3UTR+", "3UTR-",
       "skipped_exon", "always_on_exon", "start_codon", "stop_codon", "ORF"]
D_COLS = [f"D_BED_{n}" for n in BED]
REF_COLS = [f"REF_BED_{n}" for n in BED]
SEQ_COLS = ["LLR", "MLM_Prior", "MLM_Delta", "MLM_KL_mean", "MLM_KL_max",
            "MLM_logprob_ref", "MLM_logprob_alt", "MLM_logprob_delta",
            "EMB_cosine_dist", "EMB_l2_dist", "EMB_max_pos_dist", "EMB_mean_pos_dist"]
WIN_BASE = ["splice_donor", "splice_acceptor", "start_codon", "stop_codon"]
WIN_COLS = [f"WIN_{b}_{d}{s}" for b in WIN_BASE for d in ("gain", "loss") for s in ("", "_pos")]


def norm_chrom(s):
    return s.astype(str).str.replace("^chr", "", regex=True)


def mk_key(df, species=None):
    sp = df["species"] if species is None else pd.Series(species, index=df.index)
    return (sp.astype(str) + ":" + norm_chrom(df["chrom"]) + ":" + df["pos"].astype(str)
            + ":" + df["ref"].astype(str) + ":" + df["alt"].astype(str))


# ---------------------------------------------------------------- rule layer
def v2_rule_features(kind):
    """{mechanism: [features its primary conditions read]} for rule set v2."""
    out = {}
    for mech, rule in V.get_hypothesis_logic(kind, ruleset="v2").items():
        out[mech] = sorted({c["feature"] for c in rule["primary"]})
    return out


def v2_rule_guards(kind):
    """{mechanism: [REF features a primary presence guard reads]} for rule set v2."""
    out = {}
    for mech, rule in V.get_hypothesis_logic(kind, ruleset="v2").items():
        out[mech] = sorted({(c.get("ref_feature") or V._ref_feature(c["feature"]))
                            for c in rule["primary"] if c.get("ref_min", 0) > 0})
    return out


def rules_unavailable(rows, kind, ptc_table=None):
    """Per row: v2 rules that cannot fire because an input they need is missing.

    A primary feature's column is absent or null; or a presence guard's REF column is
    absent (the engine then reads it as 0 and the guard fails); or, for the frameshift
    decay rules, the variant is not in the premature-stop table.
    """
    derived = V.add_derived_features(rows.copy(), kind, track_metadata=None, ptc_table=ptc_table)
    if "PTC_in_table" in derived.columns:  # 0 means "not in the table", not "no decay"
        for c in ("NMD_predicted", "NMD_escape"):
            if c in derived.columns:
                derived[c] = derived[c].where(derived["PTC_in_table"] == 1)
    guards = v2_rule_guards(kind)
    present = {}
    for mech, feats in v2_rule_features(kind).items():
        ok = pd.Series(True, index=rows.index)
        for f in feats:
            if f in I._COHORT_SCALED or f not in derived.columns:
                ok &= False
            else:
                ok &= derived[f].notna()
        for g in guards[mech]:
            if g not in derived.columns:
                ok &= False
        present[mech] = ok
    miss = pd.DataFrame(present)
    names = np.array(miss.columns)
    return pd.Series([";".join(names[~m]) for m in miss.to_numpy()], index=rows.index)


V1_TIER = {}
for _k in ("snp", "indel"):
    _rt = V.rule_table(_k, ruleset="v1")
    for _m, _t in zip(_rt["mechanism"], _rt["tier"]):
        V1_TIER.setdefault((_k, _m), _t)


def label_set(df, name):
    """v2 + v1 labels through the app path, plus rules_unavailable."""
    calls = I.assign_app_mechanisms(df, human=True)
    snv = (df["ref"].str.len() == 1) & (df["alt"].str.len() == 1)
    ru = pd.Series("", index=df.index)
    for kind, mask in (("snp", snv), ("indel", ~snv)):
        if mask.any():
            ru.loc[mask] = rules_unavailable(df.loc[mask], kind,
                                             ptc_table=I._ptc_table() if kind == "indel" else None)
    kinds = np.where(snv, "snp", "indel")
    out = pd.DataFrame({
        "mechanism_v2": calls["NT_Mechanism"].values,
        "tier_v2": calls["NT_Tier"].values,
        "all_mechanisms_v2": calls["NT_All_Mechanisms"].values,
        "rule_text_v2": calls["NT_Rule"].values,
        "mechanism_v1_app": calls["NT_v1_Mechanism"].values,
        "rules_unavailable": ru.values,
    }, index=df.index)
    out["tier_v1_app"] = [V1_TIER.get((k, m), np.nan) for k, m in zip(kinds, out["mechanism_v1_app"])]
    log(f"- {name}: v2 tiers " + str(out["tier_v2"].value_counts().sort_index().to_dict()))
    return out


# ---------------------------------------------------------------- variant kind
def variant_fields(ref, alt):
    rl, al = ref.str.len(), alt.str.len()
    vtype = np.where((rl == 1) & (al == 1), "SNV",
             np.where((rl < al) & (ref.str[0] == alt.str[0]) & (rl == 1), "insertion",
             np.where((rl > al) & (ref.str[0] == alt.str[0]) & (al == 1), "deletion", "delins")))
    size = (al - rl).astype(int)
    in_frame = pd.Series([None if s == 0 else bool(abs(s) % 3 == 0) for s in size], index=ref.index, dtype="object")
    return pd.Series(vtype, index=ref.index), size, in_frame


def variation_id(v):
    """ClinVar VariationID as text; a VCV accession is VCV + the zero-padded id."""
    if v is None or (not isinstance(v, str) and pd.isna(v)):
        return None
    s = str(v).strip()
    if s.upper().startswith("VCV"):
        s = s[3:].lstrip("0")
    if s.endswith(".0"):
        s = s[:-2]
    return s or None


CLASS_MAP_CACHE = {}


def clinvar_class(series):
    def one(v):
        if v is None or (isinstance(v, float) and np.isnan(v)) or str(v).strip() in ("", "nan", "None"):
            return None
        s = str(v).strip().lower()
        if "conflict" in s:
            return "conflicting"
        if s in ("p_lp", "b_lb"):
            return "Pathogenic" if s == "p_lp" else "Benign"
        if "pathogenic" in s:
            return "Pathogenic"
        if "benign" in s:
            return "Benign"
        if "uncertain" in s or s in ("vus", "uncertain_significance"):
            return "VUS"
        return "other"
    uniq = {v: one(v) for v in pd.unique(series)}
    CLASS_MAP_CACHE.update({str(k): v for k, v in uniq.items()})
    return series.map(uniq)


# ---------------------------------------------------------------- load sources
log("# MAGI reading-pass feature table — build report")
log("")
log("## Rule labels per source (v2 tier counts)")

frames = {}

# 1. cohort -------------------------------------------------------------
co = pd.read_parquet(R / "gradio_app/data/saved_results.parquet")
co_calls = label_set(co, "cohort")
co_key = mk_key(co)
assert co_key.is_unique

bw_names = json.loads(pq.ParquetFile(R / "gradio_app/data/saved_results.parquet")
                      .schema_arrow.metadata[b"bw_names"].decode())
meta = pd.read_csv(R / "gradio_app/data/functional_tracks_metadata_human.csv", encoding="utf-8-sig")
meta = meta.fillna("")
meta_d = {r.file_id: {"tissue": r.tissue, "assay": r.assay, "target": r.experiment_target}
          for r in meta.itertuples()}
import analysis as A  # noqa: E402


def cohort_tracks(idx, delta):
    parts = []
    for j, d in list(zip(idx, delta))[:3]:
        name = A._resolve_bw_name(bw_names[int(j)], None, meta_d)
        parts.append(f"{name}:{d:+.3f}")
    return "; ".join(parts)


co_tracks = [cohort_tracks(i, d) or None for i, d in zip(co["bw_idx"], co["bw_delta"])]

fs = pd.read_parquet(R / "gradio_app/data/frameshift_ptc.parquet")
fs_map = pd.Series(fs["nmd_predicted"].to_numpy(), index=mk_key(fs, "human"))
fs_map = fs_map[~fs_map.index.duplicated()]

cohort = pd.DataFrame({"key": co_key.values, "species": co["species"].values,
                       "assembly": co["assembly"].values})
for c in D_COLS + REF_COLS + SEQ_COLS:
    cohort[c] = co[c].values if c in co.columns else np.nan
cohort["top_tracks"] = co_tracks
cohort["magi_score"] = co["Global_z_sum_log"].values
cohort["clinvar_class_raw"] = co["clinvar_class"].values
cohort["omia_phenotype"] = co["omia_phenotype"].values
cohort = pd.concat([cohort, co_calls.set_index(cohort.index)], axis=1)
frames["cohort"] = cohort

# 2. vus ----------------------------------------------------------------
vus = pd.read_parquet(E / "E5_vus/vus_deltas.parquet")
vus_scored = pd.read_parquet(E / "E5_vus/e5_scored.parquet")
vus_calls = label_set(vus, "vus")
vk = mk_key(vus, "human")
assert vk.is_unique
vus_scored.index = mk_key(vus_scored, "human")
vf = pd.DataFrame({"key": vk.values, "species": "human", "assembly": "GRCh38"})
for c in D_COLS + REF_COLS + SEQ_COLS + WIN_COLS:
    vf[c] = vus[c].values if c in vus.columns else np.nan
vf["gene"] = vus["gene"].values
vf["consequence"] = vus["consequence"].values
vf["exon_distance"] = vus["dist_exon_end"].values
vf["region_class"] = vus["annot_region"].values
vf["clinvar_id"] = vus["vcv"].values
vf["clinvar_class_raw"] = vus["clnsig"].values
vf["stars"] = vus["stars"].values
vf["mechanism_v1_stored"] = vus_scored.reindex(vk)["NT_Mechanism"].values
vf["tier_v1_stored"] = vus_scored.reindex(vk)["NT_Tier"].values
vf = pd.concat([vf, vus_calls.set_index(vf.index)], axis=1)
frames["vus"] = vf

# 3. panel --------------------------------------------------------------
pv = pd.read_parquet(PANEL / "data/magi/variants.parquet")
ps = pd.read_parquet(PANEL / "results/scorecard.parquet")
pk = mk_key(pv, "human")
assert pk.is_unique
sk = ("human:" + ps["variant"].str.replace("^chr", "", regex=True)
      .str.replace(">", ":", regex=False))
assert sk.is_unique and set(sk) == set(pk), "scorecard/variants key mismatch"
ps.index = sk
ps = ps.reindex(pk)
panel_calls = label_set(pv, "panel")
pf = pd.DataFrame({"key": pk.values, "species": "human", "assembly": "GRCh38"})
for c in D_COLS + REF_COLS + SEQ_COLS + WIN_COLS:
    pf[c] = pv[c].values if c in pv.columns else np.nan
pf["top_tracks"] = pv["top_tracks"].values
pf["magi_score"] = pv["Global_z_sum_log"].values
pf["panel_fitted_score"] = ps["magi_score"].values
pf["gene"] = pv["gene"].values
pf["consequence"] = ps["csq"].values
pf["hgvs"] = ps["hgvsc"].fillna(ps["hgvsp"]).values
pf["exon_distance"] = ps["exon_distance"].values
pf["clinvar_id"] = pv["clinvar_id"].map(lambda v: None if pd.isna(v) else str(int(v))).values
pf["clinvar_class_raw"] = pv["clnsig"].replace("", None).values
pf["stars"] = pv["quality_stars"].values
pf["in_tcga"] = pv["in_tcga"].values
pf["tcga_samples"] = pv["tcga_samples"].values
pf["tcga_cohorts"] = pv["tcga_cohorts"].values
pf["mechanism_v1_stored"] = pv["NT_Mechanism"].values
pf["tier_v1_stored"] = pv["NT_Tier"].values
pf = pd.concat([pf, panel_calls.set_index(pf.index)], axis=1)
frames["panel"] = pf

# 4. mfass ---------------------------------------------------------------
mf = pd.read_parquet(E / "E1_mfass/mfass_deltas.parquet")
mfv = pd.read_parquet(E / "E1_mfass/e1_variants.parquet")
mf_calls = label_set(mf, "mfass")
mk = mk_key(mf, "human")
assert mk.is_unique
mfv.index = mk_key(mfv, "human")
mfv = mfv[~mfv.index.duplicated()].reindex(mk)
mff = pd.DataFrame({"key": mk.values, "species": "human", "assembly": "GRCh38"})
for c in D_COLS + REF_COLS + SEQ_COLS + WIN_COLS:
    mff[c] = mf[c].values if c in mf.columns else np.nan
mff["delta_psi"] = mf["delta_psi"].values
mff["gene"] = mfv["vep_gene"].values
mff["consequence"] = mfv["vep_most_severe"].values
mff["region_class"] = mfv["annot_region"].values
mff["exon_distance"] = mfv["dist_exon_end"].values
mff["mechanism_v1_stored"] = mfv["NT_Mechanism"].values
mff["tier_v1_stored"] = mfv["NT_Tier"].values
mff = pd.concat([mff, mf_calls.set_index(mff.index)], axis=1)
frames["mfass"] = mff

# 5. mpra ----------------------------------------------------------------
mp = pd.read_parquet(E / "E2_mpra/mpra_rule_calls.parquet")
mp_calls = label_set(mp, "mpra")
mpk = mk_key(mp, "human")
assert mpk.is_unique
mpf = pd.DataFrame({"key": mpk.values, "species": "human", "assembly": "GRCh38"})
for c in D_COLS + REF_COLS + SEQ_COLS + WIN_COLS:
    mpf[c] = mp[c].values if c in mp.columns else np.nan
mpf["top_tracks"] = [None if pd.isna(t) else f"{t}:{v:+.1f}"
                     for t, v in zip(mp["LFC_top_track"], mp["LFC_max_abs"])]
mpf["mpra_effect"] = mp["mpra_effect"].values
mpf["gene"] = mp["vep_gene"].values
mpf["consequence"] = mp["vep_most_severe"].values
mpf["region_class"] = mp["annot_region"].values
mpf["exon_distance"] = mp["dist_exon_end"].values
mpf["mechanism_v1_stored"] = mp["NT_Mechanism"].values
mpf["tier_v1_stored"] = mp["NT_Tier"].values
mpf = pd.concat([mpf, mp_calls.set_index(mpf.index)], axis=1)
frames["mpra"] = mpf

# ---------------------------------------------------------------- dedup
PRIORITY = ["cohort", "vus", "panel", "mfass", "mpra"]
membership = {s: set(frames[s]["key"]) for s in PRIORITY}
stacked = pd.concat([frames[s].assign(value_source=s) for s in PRIORITY], ignore_index=True)
stacked["_pri"] = stacked["value_source"].map({s: i for i, s in enumerate(PRIORITY)})
stacked = stacked.sort_values("_pri", kind="stable").drop_duplicates("key", keep="first")
df = stacked.drop(columns="_pri").reset_index(drop=True)
assert df["key"].is_unique
for s in PRIORITY:
    df[f"in_{s}"] = df["key"].isin(membership[s])

# Annotations and measurements from every source that has them, in priority order;
# model values and rule labels stay with value_source.
SHARED = ["gene", "consequence", "hgvs", "exon_distance", "region_class", "clinvar_id",
          "clinvar_class_raw", "stars", "in_tcga", "tcga_samples", "tcga_cohorts",
          "delta_psi", "mpra_effect", "panel_fitted_score", "omia_phenotype"]
for c in SHARED:
    if c not in df.columns:
        df[c] = None


def fill(col, keys, values):
    """Fill col for the given keys where it is still empty."""
    if col not in df.columns:
        df[col] = None
    m = pd.Series(np.asarray(values), index=np.asarray(keys))
    m = m[~m.index.duplicated()]
    cur = df[col]
    new = df["key"].map(m)
    df[col] = cur.where(cur.notna() & (cur.astype(str).str.len() > 0), new)


for s in PRIORITY:
    src = frames[s]
    for c in SHARED:
        if c in src.columns:
            fill(c, src["key"].values, src[c].values)

parts = df["key"].str.split(":", expand=True)
df["species"], df["chrom"], df["ref"], df["alt"] = parts[0], parts[1], parts[3], parts[4]
df["pos"] = parts[2].astype(int)
df["variant_type"], df["indel_size"], df["in_frame"] = variant_fields(df["ref"], df["alt"])

# ---------------------------------------------------------------- annotations
# rationale cohort: stav tables
stav_snp = pd.read_parquet(R / "data/stav_data/stav data/annotated_snps_signaled.parquet",
                           columns=["chrom", "pos", "ref", "alt", "#VariationID", "GeneSymbol",
                                    "gold_stars", "region_class"])
stav_ind = pd.read_parquet(R / "data/stav_data/stav data/annotated_indels_signaled.parquet",
                           columns=["chrom", "pos", "ref", "alt", "#VariationID", "gene",
                                    "gold_stars", "region_class"]).rename(columns={"gene": "GeneSymbol"})
stav = pd.concat([stav_snp, stav_ind], ignore_index=True)
stav["key"] = mk_key(stav, "human")
stav = stav.drop_duplicates("key")
fill("gene", stav["key"], stav["GeneSymbol"].values)
fill("clinvar_id", stav["key"], stav["#VariationID"].map(lambda v: None if pd.isna(v) else str(int(v))).values)
fill("stars", stav["key"], stav["gold_stars"].values)
fill("region_class", stav["key"], stav["region_class"].values)

ind = pd.read_parquet(R / "clinvar_indel.parquet")
ind["key"] = mk_key(ind, "human")
ind = ind.drop_duplicates("key")
fill("gene", ind["key"].values, ind["gene"].values)
fill("clinvar_id", ind["key"].values, ind["variant_id"].values)
fill("stars", ind["key"].values, ind["quality_stars"].values)

# clinvar reference build, for everything still missing
need = set(df.loc[df["species"] == "human", "key"])
cv = pd.read_csv(CLINVAR, sep="\t", dtype=str,
                 usecols=["#chrom", "pos", "vcv", "clnsig", "stars", "gene", "consequence", "hgvs", "ref", "alt"])
cv["key"] = "human:" + cv["#chrom"].str.replace("^chr", "", regex=True) + ":" + cv["pos"] + ":" + cv["ref"] + ":" + cv["alt"]
cv = cv[cv["key"].isin(need)].drop_duplicates("key")
log("")
log(f"ClinVar reference build {CLINVAR.parent.name}: {len(cv)} of {len(need)} human keys matched.")
fill("gene", cv["key"], cv["gene"].values)
fill("consequence", cv["key"], cv["consequence"].values)
fill("hgvs", cv["key"], cv["hgvs"].str.strip().values)
fill("clinvar_id", cv["key"], cv["vcv"].values)
fill("stars", cv["key"], cv["stars"].values)
cvclass = pd.Series(cv["clnsig"].values, index=cv["key"])
df["clinvar_class_raw"] = df["clinvar_class_raw"].where(
    df["clinvar_class_raw"].notna(), df["key"].map(cvclass))

# animals: gene and phenotype
omia = pd.read_parquet(R / "data/results/omia_all_species_inferred_full.parquet",
                       columns=["species", "chrom", "pos", "ref", "alt", "gene", "variant_phenotype"])
omia["key"] = mk_key(omia)
omia = omia.drop_duplicates("key")
fill("gene", omia["key"], omia["gene"].values)
fill("omia_phenotype", omia["key"], omia["variant_phenotype"].values)

df["clinvar_id"] = df["clinvar_id"].map(variation_id)
df["clinvar_class"] = clinvar_class(df["clinvar_class_raw"]).fillna("none")
df["stars"] = pd.to_numeric(df["stars"], errors="coerce")
df["in_tcga"] = df["in_tcga"].fillna(False).astype(bool)

# frameshift decay flag
df["frameshift_decay_predicted"] = df["key"].map(fs_map)

# v1 labels: stored where a source stores them, app-computed for the cohort
df["mechanism_v1"] = df["mechanism_v1_stored"].where(
    df["mechanism_v1_stored"].notna(), df["mechanism_v1_app"])
df["tier_v1"] = pd.to_numeric(df["tier_v1_stored"], errors="coerce").where(
    df["tier_v1_stored"].notna(), df["tier_v1_app"])

# ---------------------------------------------------------------- derived text
deltas = df[D_COLS].to_numpy(dtype=float)
refs = df[REF_COLS].to_numpy(dtype=float)
df["max_abs_element_delta"] = np.nanmax(np.abs(np.nan_to_num(deltas, nan=0.0)), axis=1)
tier = pd.to_numeric(df["tier_v2"], errors="coerce")
df["has_signal"] = ((df["max_abs_element_delta"] >= 0.05)
                    | tier.between(0, 4)
                    | (df["variant_type"] != "SNV")).to_numpy()

order = np.argsort(-np.abs(np.nan_to_num(deltas, nan=0.0)), axis=1)
elem_names = np.array(BED)
win_values = df[[c for c in WIN_COLS if not c.endswith("_pos")]].to_numpy(dtype=float)
win_pos = df[[c.replace("_pos", "") + "_pos" for c in WIN_COLS if not c.endswith("_pos")]].to_numpy(dtype=float)
win_labels = [c[4:] for c in WIN_COLS if not c.endswith("_pos")]
llr = pd.to_numeric(df["LLR"], errors="coerce").to_numpy()
tracks = df["top_tracks"].fillna("").to_numpy() if "top_tracks" in df else np.array([""] * len(df))
fsflag = df["frameshift_decay_predicted"].to_numpy()
vtype = df["variant_type"].to_numpy()
size_a = df["indel_size"].to_numpy()
inframe = df["in_frame"].to_numpy()

sig_lines, tmpl_lines = [], []
mech = df["mechanism_v2"].fillna("").to_numpy()
tier_a = tier.to_numpy()
gene_a = df["gene"].fillna("").astype(str).to_numpy()
csq_a = df["consequence"].fillna("").astype(str).to_numpy()
chrom_a, pos_a, ref_a, alt_a = (df[c].to_numpy() for c in ("chrom", "pos", "ref", "alt"))

for i in range(len(df)):
    parts = []
    top_name = top_txt = None
    shown = 0
    for j in order[i]:
        d = deltas[i, j]
        if not np.isfinite(d) or abs(d) < 0.05 or shown >= 8:
            break
        r = refs[i, j]
        txt = f"{elem_names[j]} {d:+.2f}" + (f" (ref {r:.2f})" if np.isfinite(r) else "")
        if shown == 0:
            top_name, top_txt = elem_names[j], f"{elem_names[j]} {d:+.2f}"
        parts.append(txt)
        shown += 1
    if parts:
        parts = ["elements: " + ", ".join(parts)]
    if tracks[i]:
        parts.append("tracks: " + "; ".join(str(tracks[i]).split("; ")[:3]))
    wparts = []
    for k, lab in enumerate(win_labels):
        v = win_values[i, k]
        if np.isfinite(v) and abs(v) > 0.2:
            p = win_pos[i, k]
            wparts.append(f"{lab} {v:+.2f}" + (f"@{int(p):+d}" if np.isfinite(p) else ""))
    if wparts:
        parts.append("windows: " + ", ".join(wparts))
    if np.isfinite(llr[i]):
        parts.append(f"LLR {llr[i]:+.2f}")
    if vtype[i] != "SNV":
        size_i = int(size_a[i])
        fstxt = f"length change {size_i:+d} bp"
        if inframe[i] is True:
            fstxt += ", in frame"
        elif inframe[i] is False:
            fstxt += ", frameshift"
        if not pd.isna(fsflag[i]):
            fstxt += ", NMD predicted" if bool(fsflag[i]) else ", NMD escape predicted"
        parts.append(fstxt)
    sig_lines.append("; ".join(parts) if parts else "no change above the 0.05 floor")

    where = f"{chrom_a[i]}:{pos_a[i]} {ref_a[i]}>{alt_a[i]}"
    bits = [f"{vtype[i]} at {where}"]
    if gene_a[i]:
        bits.append(f"in {gene_a[i]}")
    if csq_a[i]:
        bits.append(f"({csq_a[i]})")
    head = " ".join(bits)
    if not mech[i] or mech[i] == "UNCERTAIN_SIGNIFICANCE":
        call = "rule set v2 makes no specific call"
    else:
        call = f"rule set v2 calls {mech[i]}" + (f", tier {int(tier_a[i])}" if np.isfinite(tier_a[i]) else "")
    tail = f"largest annotation change {top_txt}" if top_txt else "no annotation change above the 0.05 floor"
    tmpl_lines.append(f"{head}: {call}; {tail}.")

df["signals_line"] = sig_lines
df["template_line"] = tmpl_lines

# ---------------------------------------------------------------- read groups
rg = pd.Series(9, index=df.index)
rg[df["in_panel"] & df["clinvar_class"].isin(["Pathogenic", "Benign"]) & tier.between(0, 4)] = 5
rg[(df["in_mfass"] | df["in_mpra"]) & df["has_signal"]] = 4
rg[df["in_tcga"]] = 3
rg[df["clinvar_class"].isin(["VUS", "conflicting"]) & df["has_signal"]] = 2
rg[df["in_cohort"]] = 1
df["read_group"] = rg

# ---------------------------------------------------------------- column order
KEEP = (["key", "species", "chrom", "pos", "ref", "alt", "assembly", "variant_type", "indel_size", "in_frame"]
        + [f"in_{s}" for s in PRIORITY] + ["value_source"]
        + ["gene", "consequence", "hgvs", "exon_distance", "region_class",
           "clinvar_id", "clinvar_class", "stars", "in_tcga", "tcga_samples", "tcga_cohorts",
           "delta_psi", "mpra_effect", "omia_phenotype"]
        + D_COLS + REF_COLS + SEQ_COLS + ["top_tracks"] + WIN_COLS
        + ["magi_score", "panel_fitted_score",
           "mechanism_v2", "tier_v2", "all_mechanisms_v2", "rule_text_v2",
           "mechanism_v1", "tier_v1", "rules_unavailable", "frameshift_decay_predicted",
           "max_abs_element_delta", "has_signal", "signals_line", "template_line", "read_group"])
for c in KEEP:
    if c not in df.columns:
        df[c] = None
out = df[KEEP].copy()
for c in ["exon_distance", "delta_psi", "mpra_effect", "tcga_samples", "magi_score",
          "panel_fitted_score", "tier_v2", "tier_v1", "stars"]:
    out[c] = pd.to_numeric(out[c], errors="coerce")
for c in ["gene", "consequence", "hgvs", "region_class", "clinvar_id", "tcga_cohorts",
          "top_tracks", "omia_phenotype", "mechanism_v1"]:
    out[c] = out[c].map(lambda v: None if (v is None or (not isinstance(v, str) and pd.isna(v))) else str(v))
out.to_parquet(OUT / "variants.parquet", index=False)
log("")
log(f"Wrote {OUT / 'variants.parquet'}: {len(out)} rows, {len(out.columns)} columns.")

# ---------------------------------------------------------------- checks
log("")
log("## Checks")


def check(name, ok, detail):
    checks.append((name, ok, detail))
    log(f"- {'PASS' if ok else 'FAIL'} — {name}: {detail}")


check("unique key", out["key"].is_unique, f"{len(out)} rows, {out['key'].nunique()} unique keys")

s4 = pd.read_csv(R / "rebuttal/analyses/out/s4_snv_mechanism_assignments.csv")
s4["key"] = mk_key(s4, "human")
cohort_v1 = pd.Series(cohort["mechanism_v1_app"].values, index=cohort["key"])
pub = s4.set_index("key")["NT_Mechanism"]
common = pub.index.intersection(cohort_v1.index)
eq = (cohort_v1.loc[common] == pub.loc[common])
check("cohort v1 matches the published rationale-SNV labels",
      len(common) == 9786 and bool(eq.all()), f"{int(eq.sum())} of {len(common)} exact (expected 9786)")

tc = cohort["tier_v2"].value_counts().to_dict()
exp = {0: 12649, 1: 798, 2: 99}
got = {k: int(tc.get(k, 0)) for k in exp}
check("cohort v2 tier counts", got == exp, f"got {got}, expected {exp}")

hum_cohort = out[(out["in_cohort"]) & (out["species"] == "human") & (out["value_source"] == "cohort")]
n_cls = int((hum_cohort["clinvar_class"] != "none").sum())
check("ClinVar class on every human cohort row", n_cls == 54040,
      f"{n_cls} of {len(hum_cohort)} human cohort rows have a class (expected 54040)")

ov = sorted(membership["cohort"] & membership["panel"])
a = pd.Series(cohort["mechanism_v2"].values, index=cohort["key"]).reindex(ov)
b = pd.Series(frames["panel"]["mechanism_v2"].values, index=frames["panel"]["key"]).reindex(ov)
agree = (a == b)
at = pd.Series(cohort["tier_v2"].values, index=cohort["key"]).reindex(ov)
bt = pd.Series(frames["panel"]["tier_v2"].values, index=frames["panel"]["key"]).reindex(ov)
check("cohort/panel overlap size", len(ov) == 6234, f"{len(ov)} overlapping variants (expected 6234)")
log(f"- cohort vs panel v2 mechanism agreement on the overlap: {agree.mean():.3f} "
    f"({int(agree.sum())} of {len(ov)}); tier agreement {(at == bt).mean():.3f}")
log("- top disagreements (cohort -> panel): "
    + str(pd.DataFrame({"a": a[~agree], "b": b[~agree]}).groupby(["a", "b"]).size()
          .sort_values(ascending=False).head(6).to_dict()))

self_flag = [m in (r or "").split(";") for m, r in zip(out["mechanism_v2"].fillna(""), out["rules_unavailable"])]
check("no row is labelled by a rule it lists as unavailable", not any(self_flag),
      f"{int(np.sum(self_flag))} rows contradict themselves")

ids = out["clinvar_id"].dropna()
check("ClinVar IDs are plain VariationIDs", bool(ids.str.fullmatch(r"\d+").all()),
      f"{len(ids)} IDs, {int((~ids.str.fullmatch(r'\d+')).sum())} not numeric")

p9 = out[(out["read_group"] == 9) & (out["clinvar_class"] == "Pathogenic")]
log(f"- Pathogenic rows that get the template line only: {len(p9)}, of which "
    f"{int(((p9['variant_type'] != 'SNV') & (p9['in_frame'] == False)).sum())} are frameshift-length indels "  # noqa: E712
    "whose decay call needs the premature-stop table.")

# ---------------------------------------------------------------- summary
log("")
log("## Rows per read group")
log("")
log("| read group | rows | genes | " + " | ".join(PRIORITY) + " |")
log("|---|---|---|" + "---|" * len(PRIORITY))
for g, sub in out.groupby("read_group"):
    log(f"| {g} | {len(sub)} | {sub['gene'].dropna().nunique()} | "
        + " | ".join(str(int(sub[f'in_{s}'].sum())) for s in PRIORITY) + " |")

log("")
log("## Read group by ClinVar class")
log("")
tab = pd.crosstab(out["read_group"], out["clinvar_class"])
log(tab.to_markdown())

log("")
log("## Coverage per value source")
log("")
log("| source | rows | gene | consequence | ClinVar ID | HGVS |")
log("|---|---|---|---|---|---|")
for s, sub in out.groupby("value_source"):
    log(f"| {s} | {len(sub)} | " + " | ".join(
        f"{sub[c].notna().mean():.2f}" for c in ("gene", "consequence", "clinvar_id", "hgvs")) + " |")

log("")
log("## signals_line length (characters)")
log("")
log("| read group | median | 90th percentile |")
log("|---|---|---|")
L = out["signals_line"].str.len()
for g, sub in L.groupby(out["read_group"]):
    log(f"| {g} | {int(sub.median())} | {int(sub.quantile(0.9))} |")

log("")
log("## v2 rules that cannot fire, by value source")
log("")
for s, sub in out.groupby("value_source"):
    counts = {}
    for v in sub["rules_unavailable"].fillna(""):
        for r in filter(None, v.split(";")):
            counts[r] = counts.get(r, 0) + 1
    always = sorted(r for r, n in counts.items() if n == len(sub))
    sometimes = sorted((r for r, n in counts.items() if n < len(sub)), key=lambda r: -counts[r])
    log(f"- **{s}** ({len(sub)} rows): never able to fire — {', '.join(always) or 'none'}; "
        + "missing on some rows — " + (", ".join(f"{r} ({counts[r]})" for r in sometimes[:8]) or "none"))

log("")
log("## How to read the columns")
log("")
log("- `value_source` says which source the model values and the recomputed rule labels come from; "
    "the `in_*` flags say which sources contain the variant at all.")
log("- `top_tracks` is not on one scale: cohort rows carry the raw change in the three largest tissue "
    "tracks, panel and MPRA rows carry that source's own summary string, in which the panel's numbers are "
    "z-scores and can include annotation elements next to tissue tracks. Compare tracks only within a source.")
log("- `magi_score` is the paper's Global_z_sum_log, present for cohort and panel rows only. "
    "`panel_fitted_score` is the panel's own fitted 0-1 score and is a different quantity.")
log("- `clinvar_id` is a VCV accession where it came from the ClinVar reference build, and a plain "
    "VariationID where it came from the rationale tables or the panel.")
log("- `mechanism_v1`/`tier_v1` are the stored v1 labels for the vus, panel, mfass and mpra sources, and "
    "recomputed through the same app code path for the cohort, which stores none.")
log("- The two accessibility rules read the full DNase track deltas, which only the panel and MPRA sources "
    "keep, so they can never fire elsewhere. Frameshift decay rules need the premature-stop table, which "
    "covers ClinVar frameshifts only.")

failed = [n for n, ok, _ in checks if not ok]
log("")
log("## Bottom line")
log("")
log(f"{len(out)} unique variants, one row each, from five scored sources; "
    f"{int((out['read_group'] < 9).sum())} are in a read group an LLM will read (groups 1-5) "
    f"and {int((out['read_group'] == 9).sum())} get the template line only. "
    + ("All checks passed." if not failed else f"FAILED checks: {', '.join(failed)}."))

(OUT / "BUILD_REPORT.md").write_text("\n".join(report) + "\n")
print("\n".join(f"{'PASS' if ok else 'FAIL'} {n}" for n, ok, _ in checks))
if failed:
    sys.exit(1)
