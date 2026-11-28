# Heterogeneity and treatment-associated program activity

Code for Fig. 2a–e, Extended Data Fig. 3a and Extended Data Fig. 4a–f. 

## Scripts 

This folder uses the repository-root [`config.R`](../config.R), folder 01 scores and shared annotations. Run each script from the repository root in a separate R process:

| Script | Analysis and figures |
|---|---|
| `01_site_heterogeneity.R` | Treatment-naïve site/patient variance decomposition; Fig. 2a. Saves the site EMMs and pairwise comparisons used by script 02. |
| `02_site_activity.R` | Site-activity circle plots, Fig. 2b–e; site EMMs with confidence intervals, Extended Data Fig. 3a. |
| `03_treatment_effects.R` | Within-site post-NACT and relapse comparisons and solid–ascites interaction contrasts; Extended Data Fig. 4a–f. |

```bash
Rscript 03_heterogeneity_and_treatment/01_site_heterogeneity.R
Rscript 03_heterogeneity_and_treatment/02_site_activity.R
Rscript 03_heterogeneity_and_treatment/03_treatment_effects.R
```

## Inputs

| Input | Required contents |
|---|---|
| `cfg$inputs$metadata`, `data/meta.RDS` | Sample metadata with `Sample_name_unique`, `Patient`, `tissueSite`, and `treatmentPhase`. |
| `results/01_tp_derivation/int/sample_gm_scores.RDS` | Sample x program score matrix from folder 01. Row names are RNA sample IDs; columns are program IDs. The path follows `cfg$results_dir`. |
| `data/annotations/tp_program_annotations.tsv` | ID-to-name/block mapping, colors and display order, under `cfg$annotations_dir`. |

