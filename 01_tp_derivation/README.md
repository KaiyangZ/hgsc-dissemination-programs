# Transcriptional program derivation

Code for the transcriptional-program derivation and characterization: Fig. 1b, Extended Data Fig. 1a–c and Supplementary Table 1.

## Scripts

| Script | Analysis |
|---|---|
| `01_prepare_expression.R` | Cancer-cell-specific expression, normalization, and HVG selection |
| `02_select_ica_dimension.R` | PCA parallel analysis, ICA screening, stability plots |
| `03_fit_ica.R` | ICA analysis with 300 initializations for selected k |
| `04_derive_candidates.R` | Loading tests, positive/negative candidate programs, weight matrices, and component scores |
| `05_test_batch_associations.R` | Batch associations, exclusion of affected components/programs, and filtered component scores |
| `06_annotate_and_score_programs.R` | ORA, program filtering, annotations, and joint program activity scores |
| `07_plot_programs.R` | Program overview, marker-loading and ORA plots, gene-set table, and Supplementary Table 1 |

```bash
Rscript 01_tp_derivation/01_prepare_expression.R
Rscript 01_tp_derivation/02_select_ica_dimension.R
Rscript 01_tp_derivation/03_fit_ica.R
Rscript 01_tp_derivation/04_derive_candidates.R
Rscript 01_tp_derivation/05_test_batch_associations.R
Rscript 01_tp_derivation/06_annotate_and_score_programs.R
Rscript 01_tp_derivation/07_plot_programs.R
```
