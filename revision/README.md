# Revision analyses

Scripts, inputs and outputs for the analyses and tables added in the revision of the MAGI paper (Nucleic Acids Research). Run every script from the repository root; each finds the repository from its own path and writes to `revision/analyses/out/` or `revision/supp/`.

```bash
python revision/analyses/judge_validation_details.py --reviewer Stav=revision/manual_review/review_Stav_calls.csv
python -m unittest discover -s revision/analyses -p 'test_*.py'
```

## What each script produces

| Script | Output | Runs from this repository alone |
|---|---|---|
| `s1_rule_table.py` | Rule table exports, `supp/supp_S1_rule_table*.csv` (Supp. Table S1) | yes |
| `s3_tracks.py` | The 21 annotation elements and the 7,362 → 3,602 BigWig track selection, `supp/supp_S2_bed_elements.csv`, `supp/supp_S3_bigwig_tracks.csv` (Supp. Tables S2, S3) | yes |
| `judge_validation_details.py` | Human review against the LLM judge: agreement, Cohen's κ, class-specific F1, confusion matrix, cohort-reweighted and sample estimates with stratified bootstrap 95% CIs, `out/c4_validation_*.csv` (Supp. Note S1, Supp. Table S5) | yes |
| `test_judge_validation_details.py` | Unit tests for the metrics above | yes |
| `validate_judge_batches.py` | Check that every gene named in a model judge's reason appears in that variant's prompt | yes |
| `case_rule_traces.py` | Current rules applied to the saved deltas of the case-study variants, `out/case_rule_traces.csv` | yes |
| `splice_calls_away_from_exon_ends.py` | Splice and exon calls far from annotated MANE junctions, `out/splice_calls_away_from_exon_ends.csv` | yes |
| `s4_worked_examples.py` | Worked examples of the rule layer, `supp/supp_S4_worked_examples.md` | needs large inputs |
| `c1_tool_auc.py` | MAGI impact score next to existing predictors on the same variants, `out/c1_tool_auc.csv` | needs large inputs |
| `c3_impact_robustness.py` | Impact-score AUROC with the benign background fitted outside the evaluation set (incl. gene-aware splits), `out/c3_impact_robustness.csv` | needs large inputs |
| `c4_judge_reporting.py` | Judge class table with Wilson CIs, by ClinVar label, and partial calls by signal strength, `out/c4_*.csv` | needs large inputs |
| `c4_informative_rationales.py` | Share of concordant calls where rationale and signals are both uninformative, `out/c4_informative_rationales.csv` | needs large inputs |
| `c5_exoneration.py` | High-impact variants that are common in gnomAD, `out/c5_*.csv` | needs large inputs |
| `m4_fig2de_stats.py`, `m4_fig2de_mwu_panels.py` | Fig. 2d/e statistics (consequence-stratified Mann–Whitney U, rank-biserial r) and panels | needs large inputs |
| `sample_composition.py` | Composition of the human-review sample against the full rationale cohort, `out/sample_composition.csv` | needs large inputs |

`supp/Supplementary_Table_S4_tool_comparison.csv` is the tool comparison (Supp. Table S4), compiled from each tool's primary sources rather than computed.

`common.py` holds the shared loaders and input paths. The outputs in `out/` are the saved results used in the paper; the scripts marked "yes" regenerate them byte for byte.

## Human-review sample (`manual_review/`)

- `review_sheet.csv`: the 85 sampled ClinVar variants with the exact judge inputs the reviewer saw (15 SNVs and 10 indels per non-empty judge category, plus 8 benign SNVs and 2 benign indels).
- `review_Stav_calls.csv`: the reviewer's blinded calls.
- `judge_labels.csv`: the Gemini judge's call for each sampled variant (the same calls as Supp. Table S5).
- `population_class_weights.json`: cohort class shares used for the reweighted estimates.
- `prompts/`: system prompts and per-variant judge inputs.
- `claude_judge/`, `claude_sonnet_judge/`: two further model judges run on the same sample (see each `PROVENANCE.md`). `judge_validation_details.py` draws its bootstrap samples for all rater pairs from one seeded generator, so these files are needed to reproduce the published intervals exactly.

## Large inputs (not in Git)

Scripts marked "needs large inputs" read files over GitHub's size limit. Place them at these paths:

| Path | Contents | Source |
|---|---|---|
| `clinvar_new_deltas.parquet` | NTv3 deltas, 40,976 ClinVar SNVs, 64 kb window | `inference.py` |
| `clinvar_indel_deltas.parquet` | NTv3 deltas, 13,064 ClinVar indels | `inference_indel.py` |
| `data/stav_data/stav data/annotated_snps_signaled.parquet` | 9,786 judged SNVs with signals | `clinvar_pipeline/` |
| `data/stav_data/stav data/annotated_indels_signaled.parquet` | 12,301 judged indels with signals | `clinvar_pipeline/` |
| `LLM pipeline inputs/LLM pipeline inputs/variant_summary.txt.gz` | ClinVar variant summary | NCBI ClinVar FTP |

## Animal (OMIA) results

The animal results in the paper (589 variants: 372 SNVs, 217 indels) are the per-species deltas in `data/results/` (`dog_`, `cat_`, `chicken_deltas.parquet`) and the judge tables `analyses/generated_tables/omia_snv_judge_claude_sonnet.csv` and `omia_indel_judge_claude_sonnet_real_alleles.csv` (see `analyses/generated_tables/OMIA_CLAUDE_JUDGE.md`).
