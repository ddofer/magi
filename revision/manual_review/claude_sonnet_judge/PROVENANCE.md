# Independent LLM judge #3 — provenance

| Item | Value |
|---|---|
| Model | Claude Sonnet 5 (Anthropic), model id `claude-sonnet-5`, run through Claude Code subagents |
| Date | 2026-09-13 |
| Operator | Dan Ofer's Claude Code session (this repository), 5 subagents launched in parallel |
| Inputs | `../prompts/system_snv.txt` or `../prompts/system_indel.txt` (verbatim paper prompts, exported by the sampling script (seed 20260913; the exported sample is in this folder)) + one `../prompts/V??.txt` per variant (exact per-variant judge input, VariationID line removed) |
| Batches | `batch_snv0.json` V03…V22, `batch_snv1.json` V24…V52, `batch_snv2.json` V55…V74 (15 SNVs each); `batch_indel1.json` V37…V73 (15 indels). The first indel batch (V00…V33) was **discarded and re-run one variant per agent** (`batch_indel0_V??.json`) after `revision/analyses/validate_judge_batches.py` showed the 15-variant run had attached reasons to the wrong review_ids (e.g. its V30 entry described V32's GJB2 variant). |
| Sampling settings | Provider defaults; temperature is not user-settable in this interface. Retained calls are single-pass judgments; the first 15-indel batch was discarded and rerun after ID mismatches, as detailed above. |
| Output schema | `{"review_id", "concordance", "signal_category", "reason"}` per variant |
| Blinding | Agents were instructed to read only the system prompt and their 15 variant files and never to open the key (now `revision/manual_review/judge_labels.csv`), the review sheet, the Opus judge outputs, or any evaluation-results file. Tool-use counts per agent (17–18: 1 system prompt + 15 variants + 1 write, plus one directory creation) match that instruction. |

Differences from the paper's Gemini run that a reader should know:
- Gemini judged each variant in a separate API call. Here each agent judged 15 variants sequentially within one context, so earlier variants could in principle influence later calls.
- Gemini ran with temperature 0.1 and JSON response mode. These runs used provider defaults.
- Agents could apply the `NOT_APPLICABLE` category; Gemini never did. Sonnet: see `analyses/out/c4_judge_agreement.csv` crosstabs.

QA: `revision/analyses/validate_judge_batches.py` checks that every gene named in a reason occurs in that variant's prompt; all retained batches pass.

Results: `analyses/out/c4_judge_agreement.csv` (script `analyses/manual_review_agreement.py`).
