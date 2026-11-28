# Transcriptional programs in ovarian cancer dissemination

This repository contains analysis scripts for the manuscript **"Transcriptional programs define solid and ascitic dissemination in ovarian cancer."**

The analyses identify cancer-cell transcriptional programs in ovarian high-grade serous carcinoma and characterize their genomic and epigenomic associations, anatomical distributions, dissemination compatibility, survival associations, regulatory features, tumor-microenvironment interactions, and histomorphology.

## Repository organization

| Directory or file | Contents |
|---|---|
| [`01_tp_derivation/`](01_tp_derivation/README.md) | Expression preparation, consensus ICA, program selection, annotation and scoring |
| [`02_cnv_methylation/`](02_cnv_methylation/README.md) | CNV and DNA methylation contributions |
| [`03_heterogeneity_and_treatment/`](03_heterogeneity_and_treatment/README.md) | Site/patient heterogeneity and treatment-associated activity |
| [`04_csi/`](04_csi/README.md) | Cross-Site Inference |
| [`05_survival/`](05_survival/README.md) | Site-specific Cox models and Kaplan–Meier analyses |
| [`06_multiome_cancer/`](06_multiome_cancer/README.md) | Cancer states, accessibility, motifs, TF/pathway activity and regulatory networks |
| [`07_multiome_tme/`](07_multiome_tme/README.md) | TME annotation and CellChat interactions |
| [`08_histomorphology/`](08_histomorphology/README.md) | Tissue composition, interface morphology, collagen and nuclear texture |
| [`config.R`](config.R) | Paths for all R analyses |

Each analysis directory contains its numbered scripts directly, a README and analysis-specific `functions/`. 

Run commands from the repository root, using a fresh R process for each numbered script. Follow the branch prerequisites in each README.

