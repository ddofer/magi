---
title: MAGI Variant Interpreter
emoji: 🧬
colorFrom: purple
colorTo: blue
sdk: gradio
sdk_version: 6.13.0
python_version: "3.13"
app_file: app.py
pinned: false
license: mit
suggested_hardware: zero-a10g
---

## 🧬 MAGI Variant Interpreter

### Variant impact scoring using MAGI and the NTv3 foundation model

MAGI is a lightweight demo for reviewing variant-associated signals in a local genomic window. It uses the external NTv3 model for sequence predictions and adds MAGI scoring, annotation, ranking, and short rule-based summaries.

MAGI was developed by Dan Ofer, Stav Zok, and Michal Linial. The NTv3 model was developed by InstaDeepAI and collaborators.

## Features

- **Single Variant Analysis**: Manual input of substitutions and indels with a compact summary
- **Batch Processing**: Paste variants or upload a CSV, TSV or VCF file
- **Saved results**: The examples, the MAGI paper's 54,040 ClinVar variants (with their ClinVar class) and 589 OMIA variants in dog, cat and chicken return instantly
- **Multi-species support**: Human plus supported animals and plants via Ensembl sequence retrieval
- **Gene Annotation**: Automatic annotation using MANE Select RefSeq transcripts across changed reference bases, or both sides of an insertion
- **Ranked Signal Review**:
  - BED outputs from the NTv3 configuration
  - Filtered BigWig context tracks
  - Sequence-model metrics such as LLR, KL divergence, and embedding distances
- **Region Track View**: Interactive (zoom, hover) track scores for the top disrupted BED and BigWig outputs
- **Rule-Based Signal Interpretation**: MAGI rule match (rule set v2), its trigger and context
- **Impact Scoring**: Quantitative metrics for variant prioritization, including MAGI `Global_z_sum_log`

## Usage

### Single Variant

1. Select species and chromosome.
2. Enter a 1-based genomic position.
  Human uses GRCh38/hg38 coordinates. Non-human species use the selected species' current Ensembl assembly, and chromosome names can be bare (`1`, `X`, `MT`) or `chr`-prefixed.
3. Enter reference and alternate alleles (for example `C` → `T` for a SNP, `ATCT` → `A` for a deletion).
4. Click **Predict Impact**.

**Example:**

- Chromosome: `chr17`  
- Position: `7675088`  
- Ref: `C`  
- Alt: `T`  
- (TP53 pathogenic missense variant)

### Batch

Paste variants or upload a CSV, TSV or VCF file. Up to 10 new variants per run go through the model. The examples, saved ClinVar and OMIA variants, and recently scored variants return without it, up to 1,000 lines per run. Each line gives chromosome, 1-based position, REF and ALT, separated by commas, tabs or spaces. A header row is optional; VCF files work as they are, and multi-allelic ALTs become one row each.

```csv
chrom,pos,ref,alt
chr17,7675088,C,T
chr7,117559590,ATCT,A
chr13,32340300,GT,G
```

The run returns a summary CSV and a full CSV with track-level results (saved rows keep their 50 largest BigWig changes).

## Output Interpretation

### Impact Scores

- **MAGI `Global_z_sum_log`**: Burden score computed as `Σ log(1 + |z_j|)` across z-scored BED and BigWig delta tracks using bundled baseline statistics

  - Higher values indicate broader or stronger deviation from the baseline set
  - It measures the size of the predicted molecular change, for ranking variants
  - Non-human species are scored against the same human baseline

- **Impact_Score_BED**: Mean of top-3 largest absolute BED element deltas

- **LLR (Log-Likelihood Ratio)**: For SNVs only, log(P(ALT)/P(REF))

  - Positive: Alternate allele more likely
  - Negative: Reference allele more likely

- **KL Divergence**: Measures how much the predicted token distribution changes around the variant

  - Higher values indicate a larger local sequence-model shift

### Rule-Based Signal Interpretation

The app applies MAGI rule set v2 (`clinvar_pipeline/vendor/nt_rules_v2.py`). It shows the top match, its trigger, up to three additional matches, whether the variant sits inside the predicted ORF, and, for human variants, RNA-coverage tags from the GTEx tracks. Frameshifts inside the predicted ORF are called from the allele lengths; ClinVar frameshifts in `data/frameshift_ptc.parquet` also get their NMD prediction (FRAMESHIFT_NMD or FRAMESHIFT_NMD_ESCAPE). Saved ClinVar and OMIA results keep only their 50 largest BigWig changes, so they skip the DNase and RNA-tag features. The CSV includes all matches and the call of the v1 rules (`NT_v1_Mechanism`), without the cohort-scaled log-probability condition of the paper's indel rules. Indel results include the signed length change and its absolute value modulo three.

**MAGI baseline note:** the app bundles baseline statistics under `data/magi_baseline_stats.csv`, so `Global_z_sum_log` is computed locally.

### Functional Annotations

**BigWig tracks:**

- Histone modifications: H3K4me3, H3K27ac, H3K36me3, H3K27me3, etc.
- Chromatin accessibility: ATAC-seq, DNase-seq
- Gene expression or transcription-linked assays such as CAGE

**Direction:**

- **Increase**: Δ > 0, the predicted signal is higher for ALT
- **Decrease**: Δ < 0, the predicted signal is lower for ALT

### Region Classification

Variants are automatically classified into:

- `CODING`: Overlaps coding sequence
- `CODING, SPLICE`: Coding region near splice junction
- `SPLICE`: Intronic splice site (±2 bp from exon boundary)
- `UTR_5` / `UTR_3`: 5' or 3' untranslated region
- `PROMOTER`: Within 2 kb upstream of TSS
- `INTRONIC`: Intronic (not splice site)
- `GENIC_OTHER`: Within gene boundaries (other)
- `OTHER`: Intergenic

## Data Sources

- **Model:** InstaDeepAI/NTv3_650M_post (HuggingFace)
- **Annotation:** MANE Select v1.3 (RefSeq + Ensembl)
- **BigWig Metadata:** ENCODE v3, GTEx, FANTOM5, GEO, CATLAS
- **Reference Genome:** GRCh38/hg38. Source order: local `data/hg38.2bit`, the `GrimSqueaker/hg38-2bit` HF dataset (`MAGI_2BIT_DATASET`), local `data/hg38.fa`, then the UCSC and Ensembl REST APIs

## Species Support

- **Human:** full app support, including BigWig context tracks and MANE transcript annotation
- **Non-human animals and plants:** BED outputs and sequence-model metrics via Ensembl / Ensembl Plants sequence retrieval
- **MAGI score:** every species; non-human species use the human baseline and BED tracks only

## Runtime Behavior

- The gated NTv3 weights need the `HF_TOKEN` Space secret.
- No external LLM calls are made. Model assets come from Hugging Face. Human sequence comes from the local reference, with UCSC and then Ensembl as fallbacks; non-human sequence comes from Ensembl.

## Limitations

1. The app uses a 16 kb sequence window.
2. No phasing information is used.
3. Human uses GRCh38/hg38; non-human coordinates must match the species' current Ensembl assembly (saved OMIA results use their own, shown on the result).
4. Batch runs send at most 10 variants through the model.
5. BigWig context tracks and MANE transcript annotation are human-only.

## Citation

Dan Ofer, Stav Zok, Michal Linial. MAGI: Mechanistic Consequences of Genetic Variants via Genomic Foundation Models. *bioRxiv* 2026.05.31.729117; doi: [10.64898/2026.05.31.729117](https://doi.org/10.64898/2026.05.31.729117)

```bibtex
@article{ofer2026magi,
  title   = {MAGI: Mechanistic Consequences of Genetic Variants via Genomic Foundation Models},
  author  = {Ofer, Dan and Zok, Stav and Linial, Michal},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.05.31.729117},
  url     = {https://www.biorxiv.org/content/10.64898/2026.05.31.729117v1}
}
```

Please also cite the NTv3 model ([InstaDeepAI on Hugging Face](https://huggingface.co/InstaDeepAI)).

## Links

- **Paper:** [bioRxiv 2026.05.31.729117](https://www.biorxiv.org/content/10.64898/2026.05.31.729117v1)
- **Code:** https://github.com/ddofer/magi

## Acknowledgments

- InstaDeepAI and collaborators for developing the NTv3 model
- ENCODE, GTEx, FANTOM5 consortia for functional genomics data
- NCBI RefSeq and Ensembl for transcript annotations

