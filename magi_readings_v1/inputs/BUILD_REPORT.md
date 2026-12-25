# MAGI reading-pass feature table — build report

## Rule labels per source (v2 tier counts)
- cohort: v2 tiers {-1: 38592, 0: 12649, 1: 798, 2: 99, 3: 29, 4: 2424, 5: 38}
- vus: v2 tiers {-1: 11219, 0: 9, 1: 662, 2: 22, 3: 53, 4: 1571}
- panel: v2 tiers {-1: 213134, 0: 6601, 1: 7780, 3: 242, 4: 14892, 5: 21}
- mfass: v2 tiers {-1: 26235, 0: 54, 1: 217, 2: 76, 3: 29, 4: 1122}
- mpra: v2 tiers {-1: 3877, 0: 10, 1: 7, 4: 247}

ClinVar reference build derived_ucsc20261031_v2: 289641 of 335122 human keys matched.

Wrote /storage/users/ddofer/magi_readings_v1/inputs/variants.parquet: 335711 rows, 116 columns.

## Checks
- PASS — unique key: 335711 rows, 335711 unique keys
- PASS — cohort v1 matches the published rationale-SNV labels: 9786 of 9786 exact (expected 9786)
- PASS — cohort v2 tier counts: got {0: 12649, 1: 798, 2: 99}, expected {0: 12649, 1: 798, 2: 99}
- PASS — ClinVar class on every human cohort row: 54040 of 54040 human cohort rows have a class (expected 54040)
- PASS — cohort/panel overlap size: 6234 overlapping variants (expected 6234)
- cohort vs panel v2 mechanism agreement on the overlap: 0.986 (6149 of 6234); tier agreement 0.987
- top disagreements (cohort -> panel): {('INFRAME_INDEL', 'UNCERTAIN_SIGNIFICANCE'): 22, ('FRAMESHIFT', 'UNCERTAIN_SIGNIFICANCE'): 12, ('EXONIC_REGULATORY_ELEMENT_GAIN', 'UNCERTAIN_SIGNIFICANCE'): 8, ('SPLICE_SITE_WEAKENED', 'SPLICE_CHANGE'): 8, ('INFRAME_INDEL', 'EXON_CHANGE'): 4, ('EXONIC_REGULATORY_ELEMENT_LOSS', 'UNCERTAIN_SIGNIFICANCE'): 4}

## Rows per read group

| read group | rows | genes | cohort | vus | panel | mfass | mpra |
|---|---|---|---|---|---|---|---|
| 1 | 54629 | 5288 | 54629 | 0 | 6234 | 34 | 0 |
| 2 | 47708 | 2151 | 0 | 5363 | 41636 | 993 | 56 |
| 3 | 8649 | 90 | 0 | 0 | 8649 | 3 | 0 |
| 4 | 7580 | 1354 | 0 | 0 | 4 | 5951 | 1629 |
| 5 | 14277 | 76 | 0 | 0 | 14277 | 0 | 0 |
| 9 | 202868 | 3193 | 0 | 8173 | 171870 | 20752 | 2456 |

## Read group by ClinVar class

|   read_group |   Benign |   Pathogenic |   VUS |   conflicting |   none |   other |
|-------------:|---------:|-------------:|------:|--------------:|-------:|--------:|
|            1 |    19807 |        34233 |     0 |             0 |    589 |       0 |
|            2 |        0 |            0 | 40368 |          7340 |      0 |       0 |
|            3 |      785 |          608 |  1007 |           397 |   5750 |     102 |
|            4 |      424 |           69 |     0 |             0 |   7025 |      62 |
|            5 |     2018 |        12259 |     0 |             0 |      0 |       0 |
|            9 |    74093 |        16509 | 72996 |         15881 |  19411 |    3978 |

## Coverage per value source

| source | rows | gene | consequence | ClinVar ID | HGVS |
|---|---|---|---|---|---|
| cohort | 54629 | 0.76 | 0.75 | 0.75 | 0.75 |
| mfass | 27647 | 1.00 | 1.00 | 0.19 | 0.19 |
| mpra | 4141 | 0.93 | 1.00 | 0.03 | 0.03 |
| panel | 235758 | 1.00 | 1.00 | 0.98 | 0.99 |
| vus | 13536 | 1.00 | 1.00 | 1.00 | 1.00 |

## signals_line length (characters)

| read group | median | 90th percentile |
|---|---|---|
| 1 | 163 | 300 |
| 2 | 184 | 249 |
| 3 | 161 | 220 |
| 4 | 62 | 153 |
| 5 | 244 | 316 |
| 9 | 150 | 189 |

## v2 rules that cannot fire, by value source

- **cohort** (54629 rows): never able to fire — ACCESSIBILITY_GAIN, ACCESSIBILITY_LOSS; missing on some rows — FRAMESHIFT_NMD (13280), FRAMESHIFT_NMD_ESCAPE (13280), SEQUENCE_MODEL_DISRUPTED (217), SPLICE_SITE_DESTROYED (4), START_LOSS (4), STOP_CODON_DISRUPTION (4), CRYPTIC_SPLICE_GAIN (4), SPLICE_INDUCED_EXONIZATION (4)
- **mfass** (27647 rows): never able to fire — ACCESSIBILITY_GAIN, ACCESSIBILITY_LOSS; missing on some rows — none
- **mpra** (4141 rows): never able to fire — none; missing on some rows — none
- **panel** (235758 rows): never able to fire — none; missing on some rows — FRAMESHIFT_NMD (27457), FRAMESHIFT_NMD_ESCAPE (27457)
- **vus** (13536 rows): never able to fire — ACCESSIBILITY_GAIN, ACCESSIBILITY_LOSS; missing on some rows — none

## How to read the columns

- `value_source` says which source the model values and the recomputed rule labels come from; the `in_*` flags say which sources contain the variant at all.
- `top_tracks` is not on one scale: cohort rows carry the raw change in the three largest tissue tracks, panel and MPRA rows carry that source's own summary string, in which the panel's numbers are z-scores and can include annotation elements next to tissue tracks. Compare tracks only within a source.
- `magi_score` is the paper's Global_z_sum_log, present for cohort and panel rows only. `panel_fitted_score` is the panel's own fitted 0-1 score and is a different quantity.
- `clinvar_id` is a VCV accession where it came from the ClinVar reference build, and a plain VariationID where it came from the rationale tables or the panel.
- `mechanism_v1`/`tier_v1` are the stored v1 labels for the vus, panel, mfass and mpra sources, and recomputed through the same app code path for the cohort, which stores none.
- The two accessibility rules read the full DNase track deltas, which only the panel and MPRA sources keep, so they can never fire elsewhere. Frameshift decay rules need the premature-stop table, which covers ClinVar frameshifts only.

## Bottom line

335711 unique variants, one row each, from five scored sources; 132843 are in a read group an LLM will read (groups 1-5) and 202868 get the template line only. All checks passed.
