# Cross-Site Inference (CSI)

CSI estimation and transcriptional-program associations for Fig. 2f–i. Fig. 2f is the explanatory schematic; the supplied plotting code produces the three association panels in Fig. 2g–i.

## Scripts  

Run from the repository root using the shared [`config.R`](../config.R); no analysis-specific configuration is needed.

| Script | Purpose |
|---|---|
| `01_prepare_inputs.R` | Combine metadata, batch-filtered ICA scores and program scores; retain treatment-naïve tumors. |
| `02_csi_associations.R` | Estimate Adn→Asc, Adn→Ome and Adn→Per CSI; fit program associations, 2,000 patient bootstraps and the LOMO sensitivity analysis. |
| `03_plot_associations.R` | Read saved results; export the combined association table and volcano panels ordered Ome, Per, Asc. |

```bash
Rscript 04_csi/01_prepare_inputs.R
Rscript 04_csi/02_csi_associations.R
Rscript 04_csi/03_plot_associations.R
```

## Inputs

Paths follow `cfg$inputs$metadata`, `cfg$results_dir`, and `cfg$annotations_dir`.

| Input | Required contents |
|---|---|
| `data/meta.RDS` | Sample metadata. |
| `results/01_tp_derivation/int/sample_component_scores.RDS` | Numeric samples x ICA components; columns such as `C01`. |
| `results/01_tp_derivation/int/comp_res_pooled.RDS` | Batch results: `feature_id`, `R2_batch`, `p_batch`. |
| `results/01_tp_derivation/int/sample_gm_scores.RDS` | Samples x programs scores. |
| `data/annotations/tp_program_annotations.tsv` | Transcriptional program names, blocks and colors. |

