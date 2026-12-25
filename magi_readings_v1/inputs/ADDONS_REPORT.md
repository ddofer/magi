
## 1. Reference values for panel rows

- delta shards: 242670 unique variant keys with REF values
- panel rows matched in the shards: 235758 of 235758 (100.00%)
- join check: the shards' D_BED values match the table's on 100.00% of matched rows (0 differing cells)
- REF_BED filled on 100.00% of panel rows (0 still empty)
- REF_BED present on 98.77% of all rows

## 1b. Gene symbols

- rows whose gene was a 0/1 flag (build_features.py read the wrong column): 12301; 12141 took a symbol from the HGVS bracket, 160 had none
- human rows with no gene but an HGVS bracket: 13504 filled
- gene present on 95.91% of rows; 6401 distinct gene_primary symbols

## 2. Gene, protein change and population scores from dbNSFP

- dbNSFP rows read for the 294602 human SNVs: 431822 (one per transcript set)
- dbNSFP matched 178098 variants
- match rate per set (human SNVs):

| set | human SNVs | dbNSFP match | AlphaMissense (missense only) | REVEL (missense only) | CADD | gnomAD AF |
|---|---|---|---|---|---|---|
| cohort | 40977 | 96.7% | 98.1% | 90.8% | 96.7% | 59.4% |
| mfass | 27647 | 34.6% | 98.1% | 95.2% | 34.6% | 32.3% |
| mpra | 4141 | 0.0% | 100.0% | 100.0% | 0.0% | 0.0% |
| panel | 208301 | 61.8% | 99.4% | 96.4% | 61.8% | 26.8% |
| vus | 13536 | 1.3% | 24.7% | 16.2% | 1.3% | 0.9% |

- cohort SNVs: gene now on 97.3%, consequence on 97.2% (was 68.2% / 68.2%)
- transcript used for the per-transcript fields: {'MANE Select': 173323, 'first transcript': 4577, 'VEP canonical': 198}
- dbNSFP covers coding and splice-site SNVs only, so intronic and intergenic SNVs do not match.
