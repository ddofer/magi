# MAGI readings v1

Version 1, 24 December 2026. Not part of the paper.

This folder holds three things:

- one table of all 335,711 variants MAGI has scored;
- a plain-language reading of the MAGI result for 99,550 of them;
- a second LLM judge for the 22,087 ClinVar variants judged in the paper.

Use it to look up what MAGI predicts for a variant, to pick variants of uncertain significance for a splicing or reporter assay, or to see where the MAGI rules hold and where they fail. Everything is built from NT predictions already on disk.

MAGI compares the NT (Nucleotide Transformer) predictions for the reference and the alternate allele. For each of 21 annotation elements (exon, intron, splice donor, enhancer and so on) it gives the change and the reference value. Rules then map the changes to a mechanism and a tier, where tier 0 is the most severe.

A reading says, in one or two sentences, what those changes and rules show for a variant, and quotes the numbers it rests on:

> MYBPC3 chr11:47333955 G>T, synonymous, ClinVar VUS. *A synonymous change that removes the exon: constitutive exon -0.60 (ref 0.77) with intron +0.61 (ref 0.18) and reading frame -0.63 (ref 0.81).* Mechanism: splicing, strong. Damage 5. Test: RNA assay.

## Files

| File | Rows | What it holds |
|---|---|---|
| `variants.parquet` | 335,711 | 135 MB; on Hugging Face, not in the repository (https://huggingface.co/datasets/GrimSqueaker/magi-variant-readings). Every scored variant: position, gene, consequence, ClinVar class, the 21 element changes and their reference values, sequence scores, MAGI rule and tier, MAGI score, a code-written summary line (`magi_line`), and the reading where one exists. Coding SNVs also carry the protein change, phyloP and gnomAD frequency from dbNSFP. AlphaMissense, REVEL and CADD are in the cluster copy only: their licences do not allow redistribution. |
| `magi_readings.tsv.gz` + `.tbi` | 335,122 | The same for human variants (GRCh38), sorted and tabix-indexed, 20 columns, for annotating a VCF. The 589 animal variants are in the parquet only. |
| `readings.parquet` | 99,550 | The readings alone, with the model, prompt version and number check per row. |
| `gene_patterns.parquet` | 9,309 | One line per gene per batch on what its variants have in common; 8,154 are filled. |
| `genes.parquet` | 11,176 | Per gene: full name, strand, MANE transcript, exon count, GenCC diseases with inheritance, ClinGen haploinsufficiency, gnomAD pLI and LOEUF, variant and reading counts. |
| `verdicts.parquet` | 22,087 | Opus judge verdict per variant next to the paper's Gemini verdict. |
| `shortlist.csv` | 2,692 | VUS and conflicting variants with a damaging reading that rests on model outputs. |
| `rule_audit.csv`, `judge_agreement.csv`, `repeat_read_agreement.csv` | | The tables behind the numbers below. |

Look up one position (this prints the MYBPC3 row above):

```
tabix magi_readings.tsv.gz chr11:47333955-47333955
```

Join the tables on `key` (`species:chrom:pos:ref:alt`).

## What was scored and what was read

| Set | Scored | With a reading |
|---|---|---|
| Paper cohort, human (ClinVar and benchmark benign) | 54,040 | 26,841 |
| Animal causal variants (OMIA) | 589 | 342 |
| Near-exon VUS set | 13,536 | 5,363 |
| DNA-repair panel, 90 genes (ClinVar and TCGA) | 242,670 | 64,549 |
| of these, seen in TCGA tumours | 9,316 | 3,906 |
| Splice assay (MFASS, measured change in exon inclusion) | 27,733 | 6,956 |
| Reporter assay (MPRA, measured change in expression) | 4,141 | 1,685 |

The sets overlap; the table has 335,711 unique variants. A variant got a reading when it met both conditions:

- It is in the paper cohort, is a ClinVar VUS or conflicting variant, was seen in a TCGA tumour, has an assay measurement, or is a labelled panel variant with a MAGI rule.
- An element changes by 0.05 or more, or a rule fired.

All other variants carry `magi_line` only. 47,270 readings are of VUS or conflicting variants.

Panel variants were relabelled here with the paper's rule set (v2), including the frameshift rules; 26,229 labels differ from the older panel files. `value_source` names the pipeline run each row's values come from. TCGA columns hold tumour counts and cancer types only.

## How a reading was made

Claude Opus 5.6 (medium effort) read about 50 variants of one gene per call. For each variant it saw:

- type, consequence and position in the gene;
- ClinVar class or other label;
- the MAGI rule and tier, and predicted decay for frameshifts;
- every element change of 0.05 or more, with its reference value;
- the assay measurement, if any, and the tissue tracks that change most;
- the sequence log-likelihood ratio and the MAGI score.

The prompt is `run/reading_prompt.md`.

| Column | Values |
|---|---|
| `reading` | Up to two sentences. Numbers are quoted as "element change (ref value)". |
| `reading_mechanism` | splicing, start_or_stop, reading_frame, regulatory, utr_or_polyA, none_seen. A mechanism needs a fired rule, a strong change, or a moderate change backed by a second element. |
| `reading_strength` | none, weak, moderate, strong. |
| `reading_damage` | 1 to 5: how badly the transcript is likely affected. 1 no effect seen; 2 weak change; 3 moderate change of unclear outcome; 4 a named element largely lost or gained; 5 transcript very likely broken. |
| `reading_rule_check` | Does the reading agree with the MAGI rule: agree, partly, disagree, signal_without_rule, rule_without_signal, no_rule_no_signal. |
| `reading_unusual_type`, `reading_unusual` | A flag and one sentence when something stands out: label_conflict, assay_conflict, gained_element, rule_mismatch, rare_pattern. |
| `reading_unsure_type`, `reading_unsure` | What the reading cannot settle: conflicting_signals, transcript_context, outside_model_view. |
| `reading_test` | The experiment that would check the mechanism: rna_assay, minigene, reporter_assay, protein_assay, none. |

Damage describes the predicted effect on the transcript, not pathogenicity. The reader saw the ClinVar class and the assay measurement, so its fields cannot test MAGI against either.

## What the readings show

**Variants of uncertain significance.** Of 47,270 VUS and conflicting variants read, 11,960 have a named mechanism. `shortlist.csv` lists the 2,692, in 486 genes, with damage 4 or 5 and a mechanism that rests on model outputs: 2,349 are splicing changes, and 865 of the 2,692 are annotated missense and 504 synonymous.

**Rule audit.** The reader agrees with the splice and exon rules almost every time (95% at tier 1), and with the catch-all tier 4 rules a third of the time.

| Rules | Readings | Reader agrees |
|---|---|---|
| Tier 0, from model outputs (splice site destroyed, start loss) | 2,177 | 84% |
| Tier 1, from model outputs (exon loss, exonization, cryptic splice gain) | 5,581 | 95% |
| Tier 2 | 763 | 39% |
| Tier 3 | 490 | 80% |
| Tier 4 | 17,138 | 33% |
| Frameshift rules, from allele length | 20,136 | 51% |
| Inframe indel rule, from allele length | 2,758 | 4% |

The frameshift and inframe rules fire on allele length. For them, "agrees" means the model outputs show the loss too. Three rule faults recur:

- FRAMESHIFT fires on indels annotated as intronic, UTR or splice-site: 233 of its 651 readings.
- START_CODON_WEAKENED and START_LOSS fire on ATG codons inside the gene: 95 of 185 and 156 of 983 readings are on missense variants.
- INFRAME_INDEL sits at tier 1, yet the model outputs show a matching change in 4% of its readings, and 61 of them are ClinVar benign.

3,024 readings show a change that no rule covers; 270 of these name a mechanism. `rule_audit.csv` has every rule.

**Flags.** 4,338 readings carry a flag: 1,644 gained elements, 873 assay conflicts, 810 rule mismatches, 655 label conflicts and 356 rare patterns. Label conflicts are almost all ClinVar benign variants with a strong predicted change (388 of them splicing). Rare patterns include canonical splice-site variants where the splice outputs rise.

**Lab assays.** 1,048 splice-assay variants have a large measured loss of exon inclusion (0.5 or more). From the rules alone, a tier 0 or 1 rule fired on 138 of them and on 131 of the 26,599 others. Half of the tier 0 and 1 calls are large losses. The readings flag 421 splice-assay and 452 reporter-assay variants where the model and the measurement disagree.

## Second judge

Opus 5.6 judged the same 9,786 SNVs and 12,301 indels as the paper's Gemini judge, with the same prompts and the same inputs, 25 variants per call (Gemini judged one per call). This comparison is unofficial; the paper's judge is Gemini.

| | SNVs: Opus | SNVs: Gemini | Indels: Opus | Indels: Gemini |
|---|---|---|---|---|
| Concordant | 43% | 78% | 28% | 19% |
| Partial | 34% | 9% | 45% | 24% |
| Discordant | 23% | 13% | 27% | 57% |
| Concordant or partial | 77% | 87% | 73% | 43% |

The two judges give the same verdict on 60% of SNVs (kappa 0.33) and 56% of indels (kappa 0.36). On indels Opus often says partial where Gemini said discordant.

Against the human reviewer's calls (Supplementary Table S5, the 75 variants sampled by Gemini verdict, reweighted to the cohort):

| | Same verdict as the reviewer | Same on concordant-or-partial |
|---|---|---|
| SNVs (45): Opus | 73% | 90% |
| SNVs (45): Gemini | 83% | 94% |
| Indels (30): Opus | 73% | 81% |
| Indels (30): Gemini | 52% | 73% |

On the 10 extra benign variants Opus matches the reviewer on 8 and Gemini on 5.

## Checks

- Every batch passed a format check: one row per variant, in order, with valid field values.
- Every number in a reading was checked against that variant's input. 35 of 99,550 readings quote a number that is not there; `number_check` in `readings.parquet` marks them.
- 2,046 variants (40 random batches) were read a second time:

| Field | Same in both reads | Kappa |
|---|---|---|
| Mechanism | 97.6% | 0.96 |
| Strength | 98.5% | 0.97 |
| Rule check | 96.0% | 0.94 |
| Damage, exact | 77.9% | 0.68 |
| Damage within 1 | 99.9% | |
| Damage 4 or 5, yes or no | 99.0% | 0.98 |
| Flagged unusual, yes or no | 98.9% | 0.83 |

## Rebuild

```
python inputs/panel_relabel.py                      # panel labels under rule set v2
python run/make_batches.py a|p|n                    # reader inputs
python run/assemble.py && python run/finalize.py    # readings -> out/
python judge/make_judge_batches.py && python judge/check_judge.py
python run/consistency.py && python run/summary.py  # the numbers in this file
```

Run from the folder above `out/`, with the repository's Python environment. The scripts use file paths on the authors' cluster. `make_batches.py` and `make_judge_batches.py` write the reader and judge inputs; the readings and verdicts themselves come from Opus agents, one batch file each. `inputs/variants.parquet` is the fixed starting table; `inputs/BUILD_REPORT.md` says how it was built.
