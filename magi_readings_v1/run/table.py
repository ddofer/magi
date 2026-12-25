"""The variant table every later step reads: inputs/variants.parquet with the gene, panel-label and reference-value fixes applied."""
import os, pandas as pd, numpy as np
R = "/storage/users/ddofer/magi_readings_v1/"
F = R + "inputs/variants.parquet"


def load():
    """Returns the table, the element names, and the mask of human rows that had no gene before the MANE lookup (wave n)."""
    d = pd.read_parquet(F)
    # guard: an early build wrote a 0/1 flag as the gene of cohort indels; take the symbol from the HGVS bracket
    badg = d.gene.astype(str).str.fullmatch(r"\d+") | (d.gene.isna() & d.hgvs.notna())
    d.loc[badg, "gene"] = d.loc[badg, "hgvs"].astype(str).str.extract(r"\(([A-Za-z0-9._-]+)\):")[0]
    # human rows still without a gene (benchmark benign SNVs, some reporter-assay rows) form wave n: gene and region from MANE Select
    nogene = (d.gene.isna() & (d.species == "human") & (d.value_source != "panel")).to_numpy()
    m = pd.read_parquet("/opt/hpc/ddofer/magi-rebuttal/gradio_app/data/MANE_processed.parquet", columns=["Chromosome", "Feature", "Start", "End", "gene"])
    for ch, idx in d[nogene].groupby(d.chrom.astype(str)).groups.items():
        mc = m[m.Chromosome == "chr" + ch]; pos = d.loc[idx, "pos"].to_numpy()[:, None]; hit = {}
        for feat in ("gene", "exon", "CDS"):
            f = mc[mc.Feature == feat]; inside = (pos >= f.Start.to_numpy()[None, :]) & (pos <= f.End.to_numpy()[None, :])
            hit[feat] = inside.any(1)
            if feat == "gene": d.loc[idx, "gene"] = np.where(hit[feat], f.gene.to_numpy()[inside.argmax(1)] if len(f) else None, None)
        region = np.where(hit["CDS"], "coding, protein change not annotated", np.where(hit["exon"], "UTR", np.where(hit["gene"], "intron", "outside any MANE gene")))
        d.loc[idx, "consequence"] = d.loc[idx, "consequence"].where(d.loc[idx, "consequence"].notna() & (d.loc[idx, "consequence"] != "."), pd.Series(region, index=idx))
    bed = [c[6:] for c in d.columns if c.startswith("D_BED_")]
    # panel rows: labels recomputed with reference values and frameshift decay (inputs/panel_relabel.py)
    PL = R + "inputs/panel_labels.parquet"
    if os.path.exists(PL):
        pl = pd.read_parquet(PL).set_index("key").reindex(d.key.to_numpy()); pm = (d.value_source == "panel").to_numpy() & pl.mechanism_v2.notna().to_numpy()
        for c in pl.columns: d.loc[pm, c] = pl.loc[pm, c].to_numpy()
        print("panel labels replaced:", int(pm.sum()))
    # panel rows carry no reference values; take them from the cached panel model outputs, after checking the changes agree
    RC = R + "inputs/cache_ref_bed.parquet"
    if os.path.exists(RC) and d.loc[d.value_source == "panel", "REF_BED_" + bed[0]].isna().all():
        c = pd.read_parquet(RC).reindex(d.key.to_numpy()); pm = (d.value_source == "panel").to_numpy() & c["REF_BED_exon"].notna().to_numpy()
        assert np.allclose(c.loc[pm, "D_BED_exon"].to_numpy(float), d.loc[pm, "D_BED_exon"].to_numpy(float), atol=1e-4), "cached panel changes differ from the table"
        for b in bed: d.loc[pm, "REF_BED_" + b] = c.loc[pm, "REF_BED_" + b].to_numpy()
        print("panel reference values filled:", int(pm.sum()), "of", int((d.value_source == "panel").sum()))
    D = d[["D_BED_" + b for b in bed]].to_numpy(float)
    d["max_abs_element_delta"] = np.nan_to_num(np.abs(D)).max(1)
    d["to_read"] = (d.read_group < 9) & ((d.max_abs_element_delta >= 0.05) | (d.tier_v2 >= 0))
    return d, bed, nogene
