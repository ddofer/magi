"""Write the shareable tables in out/ from the fixed variant table and the assembled readings (run assemble.py first):
variants.parquet (every scored variant, with a code-written MAGI line and the reading where one exists),
genes.parquet (gene facts from MANE, GenCC, ClinGen and gnomAD), magi_readings.tsv.gz (+ .tbi; human rows, sorted, for annotating a VCF)."""
import os, sys, pandas as pd, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from table import load, R
REF = "/storage/data/references_and_sources/"
PLAIN = {"always_on_exon": "constitutive exon", "skipped_exon": "alternatively skipped exon", "ORF": "reading frame", "enhancer_Tissue_specific": "tissue-specific enhancer",
         "enhancer_Tissue_invariant": "tissue-invariant enhancer", "promoter_Tissue_specific": "tissue-specific promoter", "promoter_Tissue_invariant": "tissue-invariant promoter",
         "CTCF-bound": "CTCF site", "5UTR+": "5' UTR", "5UTR-": "5' UTR (minus strand)", "3UTR+": "3' UTR", "3UTR-": "3' UTR (minus strand)", "protein_coding_gene": "protein-coding gene"}
d, bed, _ = load()
D = d[["D_BED_" + b for b in bed]].to_numpy(float); Rf = d[["REF_BED_" + b for b in bed]].to_numpy(float)
top = np.nan_to_num(np.abs(D)).argmax(1); i = np.arange(len(d)); dv, rv = D[i, top], Rf[i, top]
name = np.array([PLAIN.get(b, b.replace("_", " ")) for b in bed])[top]
change = np.where(np.abs(np.nan_to_num(dv)) >= 0.05, ["largest change " + n + f" {v:+.2f}" + ("" if np.isnan(r) else f" (ref {r:.2f})") for n, v, r in zip(name, dv, rv)], "no change at or above 0.05")
rule = np.where(d.tier_v2 >= 0, d.mechanism_v2.astype(str) + " (tier " + d.tier_v2.fillna(-1).astype(int).astype(str) + ")", "No rule fired")
decay = d.frameshift_decay_predicted.map({True: "; decay predicted", False: "; escape from decay predicted"}).fillna("").to_numpy()
d["magi_line"] = pd.Series(rule, index=d.index) + decay + "; " + change + "."
d["largest_change_element"] = np.where(np.abs(np.nan_to_num(dv)) >= 0.05, np.array(bed)[top], None); d["largest_change"] = np.where(np.abs(np.nan_to_num(dv)) >= 0.05, dv, np.nan)

rd = pd.read_parquet(R + "out/readings.parquet").set_index("key")
RC = ["mechanism", "strength", "rule_check", "reading", "unusual_type", "unusual", "unsure_type", "unsure", "test", "damage"]
for c in RC: d["reading_" + c if c != "reading" else "reading"] = rd[c].reindex(d.key.to_numpy()).to_numpy()
d["reading_damage"] = d.reading_damage.astype("Int64")
d["has_reading"] = d.key.isin(rd.index); d["in_reading_scope"] = d.to_read
db = pd.read_parquet(R + "inputs/cache_dbnsfp.parquet").set_index("key")   # dbNSFP: coding and splice-site SNVs only
for c in ("hgvs_protein", "alphamissense", "revel", "cadd_phred", "phylop100", "gnomad_af"): d[c] = db[c].reindex(d.key.to_numpy()).to_numpy()
d = d.drop(columns=[c for c in ("signals_line", "template_line", "to_read", "rules_unavailable", "has_signal") if c in d.columns])
for c in d.columns[d.dtypes == object]: d[c] = d[c].where(d[c].notna(), None).map(lambda v: v if v is None or isinstance(v, (bool, np.bool_)) else str(v)) if c != "frameshift_decay_predicted" else d[c]
d["frameshift_decay_predicted"] = d.frameshift_decay_predicted.astype("boolean")
d.to_parquet(R + "out/variants.parquet", index=False)
print("variants:", len(d), "| columns:", d.shape[1], "| with a reading:", int(d.has_reading.sum()), "of", int(d.in_reading_scope.sum()), "in scope")

# gene facts
m = pd.read_parquet("/opt/hpc/ddofer/magi-rebuttal/gradio_app/data/MANE_processed.parquet", columns=["Feature", "Strand", "gene", "description", "transcript_id"])
g = m[m.Feature == "gene"].drop_duplicates("gene").set_index("gene")[["description", "Strand"]].rename(columns={"description": "full_name", "Strand": "strand"})
ex = m[m.Feature == "exon"]; g["mane_transcript"] = ex.groupby("gene").transcript_id.first(); g["exons"] = ex.groupby("gene").size()
gc = pd.read_csv(REF + "gencc/2026-12-06/gencc-submissions_newformat.tsv", sep="\t", usecols=["gene_symbol", "disease_title", "classification_title", "moi_title"])
rank = {"Definitive": 0, "Strong": 1, "Moderate": 2}; gc = gc[gc.classification_title.isin(rank)].assign(r=lambda x: x.classification_title.map(rank)).sort_values("r").drop_duplicates(["gene_symbol", "disease_title"])
moi = lambda s: {"Autosomal dominant": "AD", "Autosomal recessive": "AR", "X-linked": "XL", "X-linked recessive": "XLR", "X-linked dominant": "XLD"}.get(s, str(s))
g["diseases"] = gc.groupby("gene_symbol").apply(lambda x: "; ".join(f"{t} ({moi(mi)}, {c})" for t, mi, c in zip(x.disease_title[:3], x.moi_title[:3], x.classification_title[:3])), include_groups=False)
L = [l.rstrip("\n").split("\t") for l in open(REF + "clingen/dosage_archive_20250923/ClinGen_gene_curation_list_GRCh38.tsv")]
h0 = next(k for k, l in enumerate(L) if l[0] == "#Gene Symbol"); cg = pd.DataFrame([l[:len(L[h0])] for l in L[h0 + 1:] if len(l) >= 6], columns=L[h0][:max(len(l) for l in L[h0 + 1:h0 + 2])]).drop_duplicates("#Gene Symbol").set_index("#Gene Symbol")
g["clingen_haploinsufficiency"] = cg["Haploinsufficiency Score"].astype(str) + ": " + cg["Haploinsufficiency Description"].astype(str)
gn = pd.read_csv(REF + "gnomad/4.1_constraint/gnomad.v4.1.constraint_metrics.tsv", sep="\t", usecols=["gene", "mane_select", "lof.pLI", "lof.oe_ci.upper"])
gn = gn[gn.mane_select.astype(str).str.lower() == "true"].drop_duplicates("gene").set_index("gene"); g["pLI"] = gn["lof.pLI"]; g["LOEUF"] = gn["lof.oe_ci.upper"]
cnt = d[d.species == "human"].groupby("gene").agg(variants=("key", "size"), readings=("has_reading", "sum"))
g = cnt.join(g, how="left").reset_index(); g.to_parquet(R + "out/genes.parquet", index=False)
print("genes:", len(g), "| with a full name:", int(g.full_name.notna().sum()), "| with a GenCC disease:", int(g.diseases.notna().sum()), "| with LOEUF:", int(g.LOEUF.notna().sum()))

# one sorted, indexed text file for annotating a VCF (human rows, GRCh38)
import subprocess
h = d[d.species == "human"].copy(); h["chrom"] = "chr" + h.chrom.astype(str)
cols = ["chrom", "pos", "ref", "alt", "gene", "consequence", "clinvar_id", "clinvar_class", "mechanism_v2", "tier_v2", "magi_score", "magi_line", "reading_mechanism", "reading_strength", "reading_damage", "reading", "reading_unusual_type", "reading_unusual", "reading_unsure", "reading_test"]
order = {c: k for k, c in enumerate(["chr" + str(x) for x in list(range(1, 23)) + ["X", "Y", "MT", "M"]])}
h = h.assign(_o=h.chrom.map(order).fillna(99)).sort_values(["_o", "pos", "ref", "alt"])[cols]
tsv = R + "out/magi_readings.tsv"; h.rename(columns={"chrom": "#chrom"}).to_csv(tsv, sep="\t", index=False, na_rep=".")
subprocess.run(["bgzip", "-f", tsv], check=True); subprocess.run(["tabix", "-f", "-s", "1", "-b", "2", "-e", "2", "-c", "#", tsv + ".gz"], check=True)
print("text table:", len(h), "rows ->", tsv + ".gz")
