# Histomorphology

Code for Fig. 5b–g and Extended Data Fig. 10. Analyses cover global and cancer-proximal stromal-cell proportions, cancer-cell nuclear morphology at the cancer–stroma interface, collagen organization and cancer-cell nuclear texture.

## Run order

Run commands from the repository root. Python scripts accept explicit file paths; R scripts use `cfg$histomorphology` in the single repository-root [`config.R`](../config.R).

| Script | Purpose |
|---|---|
| `01_count_cells.py` | Whole-slide cell counts |
| `02_local_stromal_proportions.py` | Cumulative centroid-neighborhood proportions | 
| `03_nuclear_morphology.py` | Nuclear shape metrics | 
| `04_interface_morphology.py` | Cancer-cell shape summaries in cached interface/interior regions |
| `05_collagen_features.py` | Collagen edges, CFOD, straight fraction and length | 
| `06_estimate_stain_matrices.py` | Slide-specific Macenko stain matrices |
| `07_global_stain_percentiles.py` | Cohort-wide stain percentiles |
| `08_nuclear_texture.py` | Tile-level nuclear texture summaries |
| `09_aggregate_features.R` | Collect per-slide CSVs and attach RNA sample IDs |
| `10_global_stromal_proportions.R` | Fig. 5b |
| `11_local_stromal_proportions.R` | Fig. 5c |
| `12_interface_eccentricity.R` | Fig. 5d, eccentricity |
| `13_interface_fractal_dimension.R` | Fig. 5d, fractal dimension |
| `14_collagen_orientation_disorder.R` | Fig. 5e |
| `15_collagen_straightness.R` | Fig. 5f |
| `16_collagen_length.R` | Fig. 5g |
| `17_nuclear_texture.R` | Extended Data Fig. 10, both metrics |

R helpers and image/stain helper modules are in `functions/`. Each numbered R script should run in a fresh R process.

### Feature extraction

The commands below illustrate one slide. 

```bash
python 08_histomorphology/01_count_cells.py SLIDE data/cells/SLIDE.feather results/08_histomorphology/raw/cell_counts
python 08_histomorphology/02_local_stromal_proportions.py SLIDE data/cells/SLIDE.feather results/08_histomorphology/raw/local_proportions
python 08_histomorphology/03_nuclear_morphology.py SLIDE data/cells/SLIDE.feather results/08_histomorphology/raw/nuclear_morphology
python 08_histomorphology/04_interface_morphology.py SLIDE data/cells/SLIDE.feather results/08_histomorphology/raw/nuclear_morphology/SLIDE.csv data/histomorphology/interface_cache results/08_histomorphology/raw/interface_morphology
python 08_histomorphology/05_collagen_features.py SLIDE data/wsi/SLIDE.mrxs data/cells/SLIDE.feather data/areas/SLIDE.feather results/08_histomorphology/raw/collagen
python 08_histomorphology/06_estimate_stain_matrices.py SLIDE data/wsi/SLIDE.mrxs data/areas/SLIDE.feather data/cells/SLIDE.feather results/08_histomorphology/raw/stain_matrices
```

Run script 06 for all slides and prepare the cohort manifest before script 07. The manifest columns are `mrxs_path`, `stain_mat_path`, `nuc_gdf_path` and `area_gdf_path`; each row describes one slide. 

```bash
python 08_histomorphology/07_global_stain_percentiles.py data/histomorphology/mrxs_gdf_stainMat_path.tsv results/08_histomorphology/int/global_percentiles.csv
python 08_histomorphology/08_nuclear_texture.py SLIDE data/wsi/SLIDE.mrxs data/cells/SLIDE.feather data/areas/SLIDE.feather results/08_histomorphology/raw/stain_matrices/SLIDE.csv results/08_histomorphology/raw/nuclear_texture results/08_histomorphology/int/global_percentiles.csv
```

### Aggregation and modeling

After producing the CSVs and providing metadata, run:

```bash
Rscript 08_histomorphology/09_aggregate_features.R
Rscript 08_histomorphology/10_global_stromal_proportions.R
Rscript 08_histomorphology/11_local_stromal_proportions.R
Rscript 08_histomorphology/12_interface_eccentricity.R
Rscript 08_histomorphology/13_interface_fractal_dimension.R
Rscript 08_histomorphology/14_collagen_orientation_disorder.R
Rscript 08_histomorphology/15_collagen_straightness.R
Rscript 08_histomorphology/16_collagen_length.R
Rscript 08_histomorphology/17_nuclear_texture.R
```

## Required inputs

| Input | Required contents |
|---|---|
| `slides_meta.tsv` | Tab-delimited `slide_name` and `rna`, mapping each slide to its RNA/tumor sample. |
| `tumor_meta.RDS` | One row per `sample`; `C04pos_status` (`Mes-ECM status`) and `C15pos_status` (`Mechano-EMP status`) with `low`/`high` values. |
| Cell segmentation Feather files | GeoDataFrames with pixel-space polygons and `class_name`. |
| Tissue-area segmentation Feather files | Pixel-space polygons and `class_name`. |
| WSIs | Original MRXS files. |
| Interface | `<slide>_cancer_area.feather` and `<slide>_cancerStroma_interface_pm16um.feather`, `...pm32um.feather`, `...pm64um.feather`.|
| Stain matrices | One CSV per slide with `H1`, `H2`, `H3`, `E1`, `E2`, `E3`; produced by script 06. |
| Percentile table | `patch_size`, `p1_H`, `p99_H`, `p1_E`, `p99_E`; produced by script 07. |

## Program-state names

`group` is the combined descriptive column. It is derived directly from the supplied binary statuses, without recomputing thresholds.

| `C04pos_status` (Mes-ECM) | `C15pos_status` (Mechano-EMP) | `group` |
|---|---|---|
| low | low | `dual-low` |
| low | high | `Mechano-EMP-high` |
| high | low | `Mes-ECM-high` |
| high | high | `dual-high` |

## Figures 

| Manuscript panel | Filename |
|---|---|
| Fig. 5b | `tern_density.pdf`; `stroma_emm.pdf` |
| Fig. 5c | `neoplastic_connective_prop_mean_center_avg_EMM.pdf` |
| Fig. 5d | `ecc_raincloud_EMM.pdf`; `fd_raincloud_EMM.pdf` |
| Fig. 5e | `cfod_EMM_supported.pdf` |
| Fig. 5f | `collagen_straightness_EMM_supported.pdf` |
| Fig. 5g | `collagen_len_EMM_supported.pdf` |
| Extended Data Fig. 10 | `patch_count_rel_mean.pdf`; `largest_patch_frac_rel_mean.pdf` |

