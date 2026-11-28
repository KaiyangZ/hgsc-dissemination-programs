# CNV and DNA methylation associations

Code for Fig. 1c, Extended Data Fig. 2 and Extended Data Fig. 3b 

## Execution

Set `cfg$cnv_methylation` in the repository-root [`config.R`](../config.R). This folder and folder 01 share `data/annotations/tp_program_annotations.tsv`.

Run each script from the repository root in a separate R process:

| Script | Analysis and figures |
|---|---|
| `01_joint_contributions.R` | Joint program-level CNV/methylation associations, both Fig. 1c panels, and residual site variance in Extended Data Fig. 3b |
| `02_gene_cnv_associations.R` | Gene-level CNV associations; Extended Data Fig. 2a–c,h |
| `03_gene_methylation_associations.R` | Gene-level methylation associations; Extended Data Fig. 2d–g,i |

```bash
Rscript 02_cnv_methylation/01_joint_contributions.R
Rscript 02_cnv_methylation/02_gene_cnv_associations.R
Rscript 02_cnv_methylation/03_gene_methylation_associations.R
```

Model and plotting helpers are in `functions/`; the joint and gene-level model helpers must not be sourced into the same analysis session because they retain some function names in common.




