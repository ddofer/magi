# MAGI readings v1

Claude Opus 5.6 read the MAGI result for 99,550 scored variants and wrote one or two sentences on each. It also judged the 22,087 ClinVar variants that Gemini judged in the paper, with the same prompts. These tables are not part of the paper.

Start with `out/README.md`. It describes the tables, how they were made, the findings and the checks.

| Folder | Holds |
|---|---|
| `out/` | The tables and their data card. |
| `run/` | The reader prompt and the scripts that build reader inputs, check the readings and make the tables. |
| `judge/` | The paper's judge prompts and the scripts that build judge inputs and check the verdicts. |
| `inputs/` | The scripts that built the starting variant table, and their reports. |

Two things are not in the repository:

- `out/variants.parquet` (135 MB): all 335,711 scored variants with every feature. It is over GitHub's 100 MB file limit, so it is on Hugging Face: https://huggingface.co/datasets/GrimSqueaker/magi-variant-readings. That copy leaves out the AlphaMissense, REVEL and CADD columns; get them from dbNSFP under their own terms.
- The reader and judge inputs and raw outputs, one file per batch, and the input tables the scripts start from.

The scripts show how the tables were made. They use file paths on the authors' cluster and do not run elsewhere unchanged.

The two reports in `inputs/` describe the starting table as it was built. They count 132,843 variants in the groups picked for reading; the 99,550 of them with a change of 0.05 or more, or a fired rule, were read. `inputs/ADDONS_REPORT.md` notes a wrong gene column on 12,301 indels; `run/table.py` repairs it.
