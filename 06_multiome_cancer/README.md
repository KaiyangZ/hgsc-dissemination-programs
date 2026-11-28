# Cancer-cell multiome analysis

Code for Fig. 3 and Extended Data Fig. 7.

## Structure and figure mapping

Set `cfg$multiome` and `cfg$multiome_cancer` in the root [`config.R`](../config.R). The YAP/TAZ gene list is included in `data/annotations/`. Run each R script in a separate process from the repository root.

| Script | Analysis and manuscript panels |
|---|---|
| `01_classify_cancer_states.R` | RNA normalization/Harmony/UMAP, cancer cell state classification, Fig. 3a UMAP/density plots, RNA markers and export of peak-to-gene links/gene coordinates. |
| `02_plot_ccn_coverage.R` | ATAC coverage-specific peak tests, CCN1/CCN2 accessibility, expression, links and TEAD-containing peak highlights; Fig. 3g. |
| `03_differential_accessibility.R` | Three program-high versus dual-low ATAC logistic-regression comparisons. |
| `04_motif_enrichment.R` | Gained/depleted-peak motif enrichment, signed motif comparison; Fig. 3b,c,i and Extended Data Fig. 7a. |
| `05_run_linger.py` | LINGER training, regulatory-network inference and cell-level TF activities. | 
| `06_tf_activity.R` | Pseudobulk TF activity, matched tests, comparative TF landscape; Fig. 3d,e. |
| `07_plot_dual_high_tf_activity.R` | Dual-high TF rank plot ordered by signed -log10(global FDR); Extended Data Fig. 7c. |
| `08_peak_linked_gene_enrichment.R` | ORA of upregulated genes positively linked to gained peaks; Fig. 3j,l and Extended Data Fig. 7b. |
| `09_progeny_activity.R` | PROGENy MLM activities, pseudobulk paired tests and standardized-effect plots; Fig. 3k,m and Extended Data Fig. 7e. |
| `10_shared_tf_network.R` | Co-regulatory network of TFs activated in both single-high states; Fig. 3f. | 
| `11_dual_high_tf_network.R` | Co-regulatory network of TFs activated in dual-high cells; Extended Data Fig. 7d. |
| `12_yap_taz_activity.R` | YAP/TAZ mechanoregulation UCell pseudobulks and matched tests; Fig. 3h. |

## Cancer-state names

The metadata column is `cancer_state`. Script 01 assigns these labels directly from the unchanged knee-threshold classifications; C04_pos/C04A is **Mes-ECM**, and C15_pos/C15A is **Mechano-EMP**.

| Mes-ECM (C04) | Mechano-EMP (C15) | `cancer_state` |
|---|---|---|
| Low | Low | `dual-low` |
| Low | High | `Mechano-EMP-high` |
| High | Low | `Mes-ECM-high` |
| High | High | `dual-high` |

## Inputs

| Input | Required contents and provenance |
|---|---|
| `cfg$multiome$object` | `multiOme.RDS`, a Seurat object with RNA and ATAC assays, RNA counts, ATAC normalized values/counts, ATAC motifs, genomic annotation, peak-to-gene links and fragment references. |
| `cfg$multiome_cancer$program_genes` | `mods_pn_ls.RDS` program genes used for scoring. |
| `cfg$multiome_cancer$msigdb_gene_sets` | `msigdbr_gsets.RDS`: a named list of Ensembl gene-ID vectors. |
| LINGER `rna.h5ad` and `atac.h5ad` | Paired exports with identical cell barcodes/order, `obs.sample_id`, `obs.cancer_state`, `var.names`, and `counts_RNA`/`counts_ATAC` layers. |
| `data/annotations/YAP_TAZ_Mechanoregulation.txt` | The `WP_MECHANOREGULATION_AND_PATHOLOGY_OF_YAPTAZ_VIA_HIPPO_AND_NONHIPPO_MECHANISMS` gene set from `c2.all.v7.5.1.symbols.gmt`. |

## Execution

```bash
# State assignment, Fig. 3a, RNA markers and link annotations
Rscript 06_multiome_cancer/01_classify_cancer_states.R

# Coverage-specific ATAC tests and Fig. 3g
Rscript 06_multiome_cancer/02_plot_ccn_coverage.R

# DA peaks and motif enrichment
Rscript 06_multiome_cancer/03_differential_accessibility.R
Rscript 06_multiome_cancer/04_motif_enrichment.R

# Use the matched H5AD exports and LINGER environment/reference files.
python 06_multiome_cancer/05_run_linger.py \
  --run-dir results/06_multiome_cancer/linger \
  --rna data/multiome/linger/rna.h5ad \
  --atac data/multiome/linger/atac.h5ad \
  --grn-dir data/multiome/linger/data_bulk \
  --mode full

# TF activity statistics 
Rscript 06_multiome_cancer/06_tf_activity.R
Rscript 06_multiome_cancer/07_plot_dual_high_tf_activity.R

# Peak-linked gene enrichment and RNA-derived pathway activity
Rscript 06_multiome_cancer/08_peak_linked_gene_enrichment.R
Rscript 06_multiome_cancer/09_progeny_activity.R

# Networks require LINGER trans-regulatory weights and script 06's results.
Rscript 06_multiome_cancer/10_shared_tf_network.R
Rscript 06_multiome_cancer/11_dual_high_tf_network.R
Rscript 06_multiome_cancer/12_yap_taz_activity.R
```

