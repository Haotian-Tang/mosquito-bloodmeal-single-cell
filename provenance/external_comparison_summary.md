# Independent external context

Source: Hixson et al. (2022), https://doi.org/10.7554/eLife.76132; BioProject PRJNA789580.

This stage uses condition-level TPM summaries from final published v2 supplementary tables, without reconstructing biological replicates.

## Observations

Four of five requested exact AAEL IDs are present in the selected panels. AAEL023187 is unlisted; its expression status is unknown.

| Gene | 24 h TPM | 48 h TPM | log2 ratio with +1 |
|---|---:|---:|---:|
| AAEL012340 (Lipase 1) | 376.26 | 2.76 | -6.650 |
| AAEL002360 (CHYM) | 7064.16 | 34.05 | -7.655 |
| AAEL004522 (GAM1) | 2523.35 | 3688.90 | 0.548 |
| AAEL008658 (LRIM16) | 27.67 | 20.42 | -0.421 |

GAM1 anterior/posterior TPM ratios are 690.8 in Sugar-fed, 309.9 in 24 h blood-fed. These are transcript concentration ratios, not cell abundance or absolute organ output.

## Interpretation and limits

- This is independent anatomical and early temporal context, not replication of the D2-D7 contrast.

- The external endpoint is 48 hours (day 2); there is no day-7 measurement.

- Whole gut and dissected regions are bulk tissues, not EC-like 1 or granulocyte populations.

- The source used chicken blood and a different laboratory protocol/colony from the single-cell study.

- Published condition-level TPM summaries do not expose replicate-level values in these workbooks.

- TPM and mean per-cell CP10K differ in assay and weighting; absolute magnitudes are not compared.

- Abdomen is not purified fat body. LRIM16 gut decrease does not test the fat-body composition result.

- An ID missing from curated functional tables is not evidence of zero expression or an absent gene.

- No p-values, FDR estimates, error bars or biological confidence intervals are calculated from these summaries.

## Reproduction

Run `python scripts/21_external_comparison.py` from the final-project root. Add `--download` only if the included source XLSX files are missing.

Each extracted value records its workbook, worksheet and original row/column. Source bytes are hashed in `data/external/source_manifest.json`.
