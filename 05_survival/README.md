# Survival associations of dissemination-associated programs

Code for the Cox forest plots and Kaplan–Meier curves in Fig. 2j–m and Extended Data Fig. 5.

## Scripts  

Run from the repository root:

```bash
Rscript 05_survival/01_cox_associations.R
Rscript 05_survival/02_plot_survival.R
Rscript 05_survival/03_kaplan_meier.R
```

| Script | Purpose |
|---|---|
| `01_cox_associations.R` | Match program scores to metadata and clinical data; fit the treatment-adjusted and fully adjusted site-specific Cox models. |
| `02_plot_survival.R` | Read saved results and generate the two forest plots. |
| `03_kaplan_meier.R` | Maxstat cutpoints and KM curves: Mes-ECM in Adn (Fig. 2j), Mechano-EMP in Ome (Fig. 2k) and Asc (Fig. 2m). |

Only treatment-naïve samples were used in this analysis. 

## Inputs

| Input | Contents |
|---|---|
| `cfg$inputs$metadata`, `data/meta.RDS` | Sample meta data. |
| `results/01_tp_derivation/int/sample_gm_scores.RDS` | Sample x program scores. Row names are RNA sample IDs; columns are program IDs. |
| `cfg$inputs$clinical`, `data/clin.RDS` | One row per `Patient`, containing `HR.signature.SBS3.pretreatment.WGS`, `residual`, `Treatment.strategy`, `Stage_FIGO2014`, `Age.at.Diagnosis`, and the **`osObj` Surv object**. |
| `data/annotations/tp_program_annotations.tsv` | Program names, blocks and colors, under `cfg$annotations_dir`. |

