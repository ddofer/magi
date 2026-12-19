"""Supp Tables S2/S3: 21 BED elements and the 7,362 -> 3,602 BigWig selection (same rule as inference.get_track_indices)."""
from common import *
cfg = json.load(open(CONFIG))
bed = cfg["bed_elements_names"]
desc = {"protein_coding_gene": "protein-coding gene body", "lncRNA": "lncRNA gene body", "exon": "exon", "intron": "intron",
        "splice_donor": "splice donor site", "splice_acceptor": "splice acceptor site", "CTCF-bound": "CTCF-bound site",
        "polyA_signal": "polyadenylation signal", "enhancer_Tissue_specific": "tissue-specific enhancer",
        "enhancer_Tissue_invariant": "tissue-invariant enhancer", "promoter_Tissue_specific": "tissue-specific promoter",
        "promoter_Tissue_invariant": "tissue-invariant promoter", "5UTR+": "5' UTR (+ strand)", "5UTR-": "5' UTR (- strand)",
        "3UTR+": "3' UTR (+ strand)", "3UTR-": "3' UTR (- strand)", "skipped_exon": "alternatively skipped exon",
        "always_on_exon": "constitutive exon", "start_codon": "start codon", "stop_codon": "stop codon", "ORF": "open reading frame"}
s2 = pd.DataFrame({"element": bed, "description": [desc.get(b, "") for b in bed],
                   "source": "NTv3_650M_post annotation (BED) head; softmax probability per nucleotide"})
s2.to_csv(ROOT / "revision/supp/supp_S2_bed_elements.csv", index=False)
assert len(bed) == 21

meta = pd.read_csv(TRACK_META, encoding="utf-8-sig")
ids = cfg["bigwigs_per_species"]["human"]
meta = meta.set_index("file_id").reindex(ids).reset_index()
key_marks = {"H3K4me3", "H3K27ac", "H3K36me3", "H3K27me3", "H3K9me3", "H3K4me1", "H3K9ac"}
def keep(r):
    assay, target, ds = str(r.assay), str(r.experiment_target), str(r.dataset)
    return (("ChIP" in assay and any(m in target for m in key_marks) and ds in ("encode_v3", "geo"))
            or (("ATAC" in assay or "DNase" in assay) and ds == "encode_v3") or ds == "fantom5" or "CAGE" in assay or ds == "gtex")
meta["kept"] = meta.apply(keep, axis=1)
meta["reason"] = np.select(
    [meta.kept & meta.assay.astype(str).str.contains("ChIP"), meta.kept & meta.assay.astype(str).str.contains("DNase|ATAC"),
     meta.kept & (meta.dataset == "fantom5"), meta.kept & (meta.dataset == "gtex")],
    ["histone ChIP-seq, 7 canonical marks", "chromatin accessibility (ENCODE)", "CAGE (FANTOM5)", "RNA-seq (GTEx)"], "excluded")
meta.to_csv(ROOT / "revision/supp/supp_S3_bigwig_tracks.csv", index=False)
print("total", len(meta), "kept", int(meta.kept.sum()))
summ = meta.groupby(["dataset", "assay", "kept"]).size().unstack(fill_value=0)
print(summ)
summ.to_csv(OUT / "s3_track_selection_summary.csv")
print(meta[meta.kept].groupby("reason").size())
