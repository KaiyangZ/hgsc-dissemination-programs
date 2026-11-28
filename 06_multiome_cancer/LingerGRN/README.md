# Preserved LINGER implementation

Original software: [Durenlab/LINGER](https://github.com/Durenlab/LINGER). Cite Yuan and Duren, *Inferring gene regulatory networks from single-cell multiome data using atlas-scale external data*, Nature Biotechnology, [doi:10.1038/s41587-024-02182-7](https://doi.org/10.1038/s41587-024-02182-7).

## Included modules and local differences

| Module | Comparison with the published 1.105 source |
|---|---|
| `pseudo_bulk.py` | Identical. Builds within-sample, state-informed neighborhood pseudobulks using joint RNA/ATAC PCs. |
| `preprocess.py` | Modified peak/motif overlap handling, filtering of unmatched peak links, identifier alignment, input-path handling and an explicit chr1–22/chrX selection. The supplied behavior is preserved. |
| `LINGER_tr.py` | Uses `min(50, number_of_training_rows)` for the SHAP background rather than always requesting 50 rows; adds explicit `weights_only=False` when loading reference model/Fisher objects. |
| `LL_net.py` | Adds explicit `weights_only=False` when loading trained models and SHAP objects. |
| `TF_activity.py` | Adds `regulon_sparse` and other local changes. The workflow calls `regulon_sparse`, not the upstream `regulon` or the Python `master_regulator` functions. |

The added `__init__.py` makes this a regular local Python package. `05_run_linger.py` adds its own directory to the import search path, so these preserved modules are used during ordinary fresh-process execution instead of a separately installed copy. The run manifest records the resolved source paths and source hashes.

