# Setup and Usage Guide

## Quick Start

MAGI is a variant interpretation app that scores genomic variants using the NTv3 foundation model.

Current runtime configuration:

- Model: `InstaDeepAI/NTv3_650M_post`
- Sequence window: `16384` bp (16 kb) by default; set `NTV3_CONTEXT_LEN=65536` to match the paper's baseline
- Batch limit: `10` variants through the model, `1,000` lines including saved results
- Reference genome (human): local `data/hg38.2bit`, else the `GrimSqueaker/hg38-2bit` HF dataset, else local `data/hg38.fa`, else UCSC / Ensembl REST

## Hugging Face Spaces

1. Create a new Space at [Hugging Face Spaces](https://huggingface.co/spaces).
2. Select the `Gradio` SDK. The MAGI Space uses CPU Basic.
3. Upload the app files from this directory and put `clinvar_pipeline/vendor/nt_mechanism_assignment.py` and `nt_rules_v2.py` at the Space root alongside `interpretation.py`.
   - On CPU Basic, include `pre-requirements.txt` so the build installs the CPU-only PyTorch wheel.
   - The app downloads `hg38.2bit` from the Hugging Face reference dataset. In `data/`, the Space needs `MANE_processed.parquet`, `Promoter_processed.parquet`, `functional_tracks_metadata_human.csv` and `magi_baseline_stats.csv` (without it there is no MAGI score), plus `saved_results.parquet` and `example_results.pkl.gz` for the saved results and `frameshift_ptc.parquet` for the NMD calls.
   - `data/MANE_processed.parquet` (~24 MB) is committed and is all the app needs; the ~235 MB CSV is optional and gitignored (if present, it is converted to parquet on first run).
4. Set the `HF_TOKEN` Space secret so the app can access the gated `NTv3_650M_post` model weights.
5. Start the Space.

Notes:

- The app downloads model weights from Hugging Face on first launch and caches them.
- Startup logs report the human reference source. A successful two-bit load reports `local-2bit`.

## Local Installation

### Prerequisites

- Python 3.10+ (Gradio 6)
- Enough disk space for the model cache and optional local genome
- Internet access for model download and, if needed, UCSC fallback sequence retrieval
- A Hugging Face account with access to `InstaDeepAI/NTv3_650M_post`

### Install dependencies

```bash
cd gradio_app
pip install -r requirements.txt
```

### Optional: download the local genome

Automatic:

```bash
python download_hg38.py
```

Manual:

```bash
wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
gunzip hg38.fa.gz
mv hg38.fa data/hg38.fa
```

If the local genome is absent, the app still runs by querying UCSC for sequence windows.

### Configure Hugging Face access

The active NTv3 model is gated. If model loading fails with an authentication error:

1. Accept the model terms at [InstaDeepAI/NTv3_650M_post](https://huggingface.co/InstaDeepAI/NTv3_650M_post)
2. Set `HF_TOKEN` in your environment

Example:

```bash
export HF_TOKEN=your_token_here
```

### Validate installation

```bash
python test_installation.py
```

This checks:

- Python dependencies
- Required annotation and metadata files
- Sequence access through the local genome or UCSC fallback

Model loading is optional and may download the 650M model:

```bash
python test_installation.py --load-model
```

### Run the app

```bash
python app.py
```

Or:

```bash
gradio app.py
```

## Input Format

### Single variant input

- Human chromosome: `chr1`-`chr22`, `chrX`, `chrY`, `chrM`
- Non-human chromosome: bare names such as `1`, `X`, `MT` or `chr`-prefixed names
- Position: 1-based coordinate for the selected species assembly
- `ref`: reference allele
- `alt`: alternate allele

Example:

- Chromosome: `chr17`
- Position: `7675088`
- Ref: `C`
- Alt: `T`

### Batch input

Paste variants or upload a CSV, TSV or VCF file. Up to 10 new variants per run go through the model. The examples, saved ClinVar and OMIA variants, and recently scored variants return without it, up to 1,000 lines per run. Each line gives chromosome, 1-based position, REF and ALT, separated by commas, tabs or spaces. A header row is optional; VCF files work as they are, and multi-allelic ALTs become one row each.

```csv
chrom,pos,ref,alt
chr17,7675088,C,T
chr7,117559590,ATCT,A
chr13,32340300,GT,G
```

The run returns a summary CSV and a full CSV. Variants scored by the model have every track; saved results keep their 50 largest BigWig changes.

## Output Overview

The single-variant view includes:

- Variant summary with gene, region class, and core metrics
- Ranked BED and BigWig signals
- Region track plot
- Full BED table
- Sequence-model metrics
- Rule-based interpretation panel

Important notes:

- `Global_z_sum_log` (MAGI score) measures the size of the predicted molecular change, for ranking variants.
- The score uses a human 64 kb baseline. The app reports the analysis window with each score.
- The interpretation panel reports the rule set v2 match, its trigger and context. The CSV includes all matches, the v1 rules' call (`NT_v1_Mechanism`) and the net indel length modulo three.

## Troubleshooting

### Model download or authentication failed

- Confirm that you accepted the model terms for `InstaDeepAI/NTv3_650M_post`
- Confirm that `HF_TOKEN` is set
- Retry after verifying network access to Hugging Face

### No local genome found

- The app can run without `data/hg38.fa`
- In that case, sequence windows are requested from the UCSC API
- For faster local runs, download `hg38.fa` into `data/`

### Slow inference

- First launch is slower because weights may need to be downloaded
- CPU inference is much slower than GPU inference
- The 650M model requires more memory than smaller NTv3 variants

### Batch upload rejected

- Give `chrom`, `pos`, `ref` and `alt` as the first four columns, or name them in a header row (VCF headers work)
- Give no more than 10 new variants, and no more than 1,000 lines

### Coordinates look wrong

- Human predictions expect GRCh38/hg38 coordinates
- Non-human predictions expect coordinates from the selected Ensembl assembly
- Non-human chromosome names can be bare or `chr`-prefixed

## Development Notes

Source-of-truth files for runtime behavior:

- `app.py`: UI, summaries, and batch handling
- `inference.py`: model loading, context length, and sequence retrieval
- `annotation.py`: region classes and annotation flags
- `analysis.py`: ranking and MAGI score computation
- `interpretation.py`: rule-based summary text

## Saved results

The app serves two saved sets without running the model:

- `data/example_results.pkl.gz`: the built-in examples at the app's window, with their region tracks. Rebuild with `python precompute_examples.py` (CPU, a few minutes) after changing the model, window or examples.
- `data/saved_results.parquet`: earlier runs: the MAGI paper's 54,040 ClinVar SNVs and indels, and 589 OMIA variants in dog (CanFam3.1), cat and chicken (GRCg6a). BED and sequence-model outputs, the MAGI score and each variant's 50 largest BigWig changes; no region track view. Rebuild with `python build_saved_results.py <ClinVar SNV deltas> <ClinVar indel deltas> <OMIA dog, cat and chicken deltas>`; these run outputs are not part of the repository.
- `data/frameshift_ptc.parquet`: NMD predictions for the ClinVar frameshifts (chrom, pos, ref, alt, nmd_predicted), from `analyses/figures/ptc_distance/frameshift_ptc_distances.csv` (`analyses/ptc_distance_vs_signal.py`).

## References

- NTv3 model page: [InstaDeepAI/NTv3_650M_post](https://huggingface.co/InstaDeepAI/NTv3_650M_post)
- NTv3 paper: [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2023.01.11.523679v2)
- Gradio docs: [gradio.app/docs](https://www.gradio.app/docs)

**Last updated:** October 2026
