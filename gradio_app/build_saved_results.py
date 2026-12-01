#!/usr/bin/env python3
"""Build data/saved_results.parquet: MAGI results from earlier runs, served without the model.

Human: the MAGI paper's ClinVar SNVs and indels. Animals: OMIA variants (dog, cat, chicken).
Keeps each variant's BED, sequence-model and embedding outputs, its MAGI score
(from all tracks), and its 50 largest BigWig changes. Comparator scores (CADD,
GPN-MSA, phyloP, ...) are left out: their terms do not allow redistribution.
Run from gradio_app/:

    python build_saved_results.py <ClinVar SNV deltas> <ClinVar indel deltas> <OMIA {dog,cat,chicken} deltas>
"""

import json
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from analysis import compute_impact_scores
from inference import _normalize_ensembl_chrom, _normalize_ucsc_chrom

OUT = "data/saved_results.parquet"
TOP_BW = 50  # matches app.PLOT_TRACK_LIMIT
KEEP = ("LLR", "MLM_", "EMB_", "REF_5mer", "ALT_5mer", "REF_BED_", "D_BED_", "indel_size")
# Coordinates and windows of the saved runs.
ASSEMBLY = {"human": "GRCh38", "canis_lupus_familiaris": "CanFam3.1", "felis_catus": "Fca126_mat1.0", "gallus_gallus": "GRCg6a"}
WINDOW_BP = {"human": 64 * 1024}  # animal runs: 16 kb

tables, bw_names = [], None
for path in sys.argv[1:]:
    pf = pq.ParquetFile(path)
    names = [c[5:] for c in pf.schema_arrow.names if c.startswith("D_BW_")]
    if names:
        assert bw_names in (None, names), "BigWig tracks differ between files"
        bw_names = names
    for batch in pf.iter_batches(batch_size=4000):
        df = batch.to_pandas()
        if "species" in df:  # OMIA runs label every non-SNV "indel"; score them as the app does, by alleles
            df = df.drop(columns="variant_type", errors="ignore")
        df = compute_impact_scores(df)
        species = df["species"] if "species" in df else pd.Series("human", index=df.index)
        human = species.eq("human")
        out = df[["chrom", "pos", "ref", "alt"] + [c for c in df.columns if c.startswith(KEEP)]].copy()
        out.insert(0, "species", species)
        out["chrom"] = [(_normalize_ucsc_chrom if h else _normalize_ensembl_chrom)(c) for h, c in zip(human, df["chrom"])]
        out["assembly"] = species.map(ASSEMBLY)
        out["analysis_window_bp"] = species.map(WINDOW_BP).fillna(16 * 1024).astype(int)
        out["clinvar_class"] = np.where(df["label"].astype(bool), "Pathogenic", "Benign") if human.all() else None
        if "variant_phenotype" in df:
            out["omia_phenotype"] = df["variant_phenotype"] + " (" + df["gene"].fillna("?") + ")"
        out["Global_z_sum_log"] = df["Global_z_sum_log"]
        delta = df[[f"D_BW_{n}" for n in names]].to_numpy(np.float32)
        ref = df[[f"REF_BW_{n}" for n in names]].to_numpy(np.float32)
        top = np.argsort(-np.nan_to_num(np.abs(delta), nan=-1), axis=1)[:, :TOP_BW]
        out["bw_idx"] = list(top.astype(np.int16))
        out["bw_delta"] = list(np.take_along_axis(delta, top, axis=1))
        out["bw_ref"] = list(np.take_along_axis(ref, top, axis=1))
        tables.append(out)
        print(f"{path}: {sum(len(t) for t in tables)} rows", flush=True)

saved = pd.concat(tables, ignore_index=True).drop_duplicates(["species", "chrom", "pos", "ref", "alt"])
floats = saved.select_dtypes("float64").columns
saved[floats] = saved[floats].astype(np.float32)
table = pa.Table.from_pandas(saved, preserve_index=False)
table = table.replace_schema_metadata({**(table.schema.metadata or {}), b"bw_names": json.dumps(bw_names).encode()})
pq.write_table(table, OUT, compression="zstd")
print(f"wrote {OUT}: {saved['species'].value_counts().to_dict()}")
