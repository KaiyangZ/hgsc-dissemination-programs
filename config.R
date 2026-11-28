# Repository paths only. Run every R script from this directory in a fresh process.
# Set these two roots before editing individual paths below. Absolute paths are valid.

cfg <- list(
  data_dir = "data",
  results_dir = "results"
)

# Transcriptional program annotations  
cfg$annotations_dir <- file.path(cfg$data_dir, "annotations")

# Shared bulk RNA-seq and clinical inputs
cfg$inputs <- list(
  metadata = file.path(cfg$data_dir, "meta.RDS"),
  clinical = file.path(cfg$data_dir, "clin.RDS"),
  gene_info = file.path(cfg$data_dir, "references", "gene2type.csv"), # tab-delimited
  prism_root = file.path(cfg$data_dir, "prism"), # out/G.tsv.gz, Z.tsv.gz, W.tsv.gz
  msigdbr_snapshot = file.path(cfg$data_dir, "references", "msigdbr_snapshot.RDS")
)

# Folder 02: CNV and DNA methylation matrices 
cfg$cnv_methylation <- list(
  cnv_matrix = file.path(cfg$data_dir, "cnv", "cn_mat.RDS"),
  methylation_matrix = file.path(cfg$data_dir, "methylation", "mval.RDS"),
  methylation_metadata = file.path(cfg$data_dir, "methylation", "sample.anno.RDS")
)

# Folders 06 and 07: Seurat object and cancer-state metadata.
cfg$multiome <- list(
  object = file.path(cfg$data_dir, "multiome", "multiOme.RDS"),
  cancer_metadata = file.path(cfg$data_dir, "multiome", "cancer_meta.RDS")
)
cfg$multiome_cancer <- list(
  program_genes = file.path(cfg$data_dir, "multiome", "mods_pn_ls.RDS"),
  msigdb_gene_sets = file.path(cfg$data_dir, "multiome", "msigdbr_gsets.RDS"),
  linger_run_dir = file.path(cfg$results_dir, "06_multiome_cancer", "linger")
)

# Folder 08: metadata and per-slide extraction outputs.
cfg$histomorphology <- list(
  slides_metadata = file.path(cfg$data_dir, "histomorphology", "slides_meta.tsv"),
  tumor_metadata = file.path(cfg$data_dir, "histomorphology", "tumor_meta.RDS"),
  cell_counts = file.path(cfg$results_dir, "08_histomorphology", "raw", "cell_counts"),
  local_proportions = file.path(cfg$results_dir, "08_histomorphology", "raw", "local_proportions"),
  interface_morphology = file.path(cfg$results_dir, "08_histomorphology", "raw", "interface_morphology"),
  collagen = file.path(cfg$results_dir, "08_histomorphology", "raw", "collagen"),
  nuclear_texture = file.path(cfg$results_dir, "08_histomorphology", "raw", "nuclear_texture")
)

