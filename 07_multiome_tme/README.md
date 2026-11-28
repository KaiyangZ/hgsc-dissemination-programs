# Tumor–microenvironment cell types and interactions

Code for TME annotation (Fig. 4a,b), CellChat inference and differential-detection summaries (Fig. 4c,d), and chord plots underlying Extended Data Fig. 8.

## Run order

Set `cfg$multiome` in the shared root [`config.R`](../config.R). Run each script in a separate R process from the repository root:

```bash
Rscript 07_multiome_tme/01_annotate_tme.R
Rscript 07_multiome_tme/02_prepare_cellchat_input.R
Rscript 07_multiome_tme/03_cellchat_interactions.R
Rscript 07_multiome_tme/04_plot_interactions.R
```

| Script | Purpose |
|---|---|
| `01_annotate_tme.R` | RNA preprocessing, patient harmonization, clustering, TME cell type annotation and marker plots |
| `02_prepare_cellchat_input.R` | Combine TME cell type labels and cancer cell state labels with normalized RNA expression |
| `03_cellchat_interactions.R` | CellChat inference and direction-specific differential LR sets | 
| `04_plot_interactions.R` | Interaction counts/strengths, category counts and chord plots | 

## Inputs

| Input | Required contents |
|---|---|
| `cfg$multiome$object` | Seurat multiome object, including RNA counts and normalized RNA data, with a matched metadata. |
| `cfg$multiome$cancer_metadata` | Cancer-state assignments, with `cell` (barcode) and `group`, or compatible folder 06 metadata with `cancer_state`. |
| `results/07_multiome_tme/int/tme_meta.RDS` | Produced by script 01, with cell barcodes as row names and `celltype.tme` annotations. |

