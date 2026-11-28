#!/usr/bin/env python3

import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import platform
import random
import sys
from datetime import datetime, timezone


def prepare_state_labels(adata):

    import pandas as pd

    legacy_states = {
        "C04A_low_C15A_low": "dual-low",
        "C04A_low_C15A_high": "Mechano-EMP-high",
        "C04A_high_C15A_low": "Mes-ECM-high",
        "C04A_high_C15A_high": "dual-high",
    }
    state_levels = list(legacy_states.values())
    aliases = {**legacy_states, **{state: state for state in state_levels}}
    columns = [name for name in ("cancer_state", "C04_C15_status") if name in adata.obs]
    if not columns:
        raise ValueError("H5AD obs must contain cancer_state or legacy C04_C15_status.")
    converted = [adata.obs[name].astype(object).map(aliases) for name in columns]
    if any(values.isna().any() for values in converted):
        raise ValueError("Missing or unrecognized cancer-state values in H5AD obs.")
    if len(converted) == 2 and not converted[0].equals(converted[1]):
        raise ValueError("cancer_state and legacy C04_C15_status disagree.")
    adata.obs["cancer_state"] = pd.Categorical(converted[0], categories=state_levels)
    legacy_labels = converted[0].map({new: old for old, new in legacy_states.items()})
    if "label" in adata.obs:
        existing = adata.obs["label"].astype(object).map(aliases)
        if not existing.equals(converted[0]):
            raise ValueError("Existing LINGER label and cancer_state disagree.")
    adata.obs["label"] = legacy_labels
    adata.obs.drop(columns=["C04_C15_status"], errors="ignore", inplace=True)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True,
                        help="LINGER working directory; contains data/ and out/.")
    parser.add_argument("--rna", help="rna.h5ad; X is reset to counts_RNA.")
    parser.add_argument("--atac", help="atac.h5ad; used in full mode.")
    parser.add_argument("--grn-dir", help="Reference data_bulk directory.")
    parser.add_argument("--mode", choices=["full", "from-trained", "activity-only"],
                        default="full")
    args = parser.parse_args()

    # data/Peaks.txt; preprocess also expects data/ beside out/.
    run_dir = Path(args.run_dir).expanduser().resolve()
    rna_path = (Path(args.rna).expanduser().resolve() if args.rna else
                run_dir.parent / "scCustomize" / "rna.h5ad")
    atac_path = (Path(args.atac).expanduser().resolve() if args.atac else
                 run_dir.parent / "scCustomize" / "atac.h5ad")
    grn_path = (Path(args.grn_dir).expanduser().resolve() if args.grn_dir else
                run_dir / "data" / "data_bulk")
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "data").mkdir(exist_ok=True)
    (run_dir / "out").mkdir(exist_ok=True)
    os.chdir(run_dir)
    GRNdir = str(grn_path) + os.sep
    outdir = str(run_dir / "out") + os.sep
    genome, method, activef = "hg38", "LINGER", "ReLU"

    source_dir = Path(__file__).resolve().parent
    sys.path.insert(0, str(source_dir))
    # Record the package actually imported, including a local modified copy.
    linger_spec = importlib.util.find_spec("LingerGRN")
    linger_roots = list(linger_spec.submodule_search_locations or []) if linger_spec else []
    linger_sources = [p for root in linger_roots for p in sorted(Path(root).rglob("*.py"))]
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    manifest_path = run_dir / "out" / ("run_manifest_" + stamp + ".json")
    manifest = {
        "started_utc": stamp, "mode": args.mode, "status": "running",
        "run_dir": str(run_dir), "rna": str(rna_path), "atac": str(atac_path),
        "grn_dir": GRNdir, "genome": genome, "method": method,
        "activation": activef, "species": "human", "network": "cell population",
        "python": platform.python_version(),
        "PYTHONHASHSEED": os.environ.get("PYTHONHASHSEED"),
        "source_sha256": {str(p): sha256(p)
                          for p in [Path(__file__).resolve(),
                                    *linger_sources]},
    }

    def save_manifest():
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    save_manifest()
    try:
        import scanpy as sc
        import pandas as pd

        manifest["versions"] = {}
        for package in ["scanpy", "anndata", "numpy", "scipy", "pandas",
                        "scikit-learn", "torch", "shap", "pybedtools"]:
            try:
                manifest["versions"][package] = importlib.metadata.version(package)
            except importlib.metadata.PackageNotFoundError:
                manifest["versions"][package] = None

        adata_RNA = sc.read_h5ad(str(rna_path))
        prepare_state_labels(adata_RNA)
        adata_RNA.obs["barcode"] = adata_RNA.obs_names
        adata_RNA.var["gene_ids"] = adata_RNA.var["names"]
        adata_RNA.X = adata_RNA.layers["counts_RNA"].copy()

        if args.mode == "full":
            adata_ATAC = sc.read_h5ad(str(atac_path))
            prepare_state_labels(adata_ATAC)
            adata_ATAC.obs["barcode"] = adata_ATAC.obs_names
            adata_ATAC.var["gene_ids"] = (
                adata_ATAC.var["names"].str.split("-", n=2, expand=True)
                .apply(lambda x: x[0] + ":" + x[1] + "-" + x[2], axis=1)
            )
            adata_ATAC.X = adata_ATAC.layers["counts_ATAC"].copy()

            if not adata_RNA.obs_names.equals(adata_ATAC.obs_names):
                raise ValueError("RNA and ATAC cells must have identical barcodes and order.")
            if not (adata_RNA.obs["sample_id"].to_numpy() ==
                    adata_ATAC.obs["sample_id"].to_numpy()).all():
                raise ValueError("Paired RNA and ATAC sample_id values differ.")
            if not adata_RNA.obs["cancer_state"].equals(adata_ATAC.obs["cancer_state"]):
                raise ValueError("Paired RNA and ATAC cancer_state values differ.")

            from LingerGRN.pseudo_bulk import pseudo_bulk
            samplelist = list(set(adata_ATAC.obs['sample_id'].values))
            TG_pseudobulk = pd.DataFrame([])
            RE_pseudobulk = pd.DataFrame([])
            singlepseudobulk = (
                adata_RNA.obs['sample_id'].unique().shape[0] *
                adata_RNA.obs['sample_id'].unique().shape[0] > 100
            )
            manifest["sample_order"] = [str(s) for s in samplelist]
            manifest["singlepseudobulk"] = bool(singlepseudobulk)
            manifest["python_random_state_before_pseudobulk"] = random.getstate()
            save_manifest()

            for tempsample in samplelist:
                adata_RNAtemp = adata_RNA[adata_RNA.obs['sample_id'] == tempsample]
                adata_ATACtemp = adata_ATAC[adata_ATAC.obs['sample_id'] == tempsample]
                TG_pseudobulk_temp, RE_pseudobulk_temp = pseudo_bulk(
                    adata_RNAtemp, adata_ATACtemp, singlepseudobulk)
                TG_pseudobulk = pd.concat([TG_pseudobulk, TG_pseudobulk_temp], axis=1)
                RE_pseudobulk = pd.concat([RE_pseudobulk, RE_pseudobulk_temp], axis=1)
                RE_pseudobulk[RE_pseudobulk > 100] = 100

            TG_pseudobulk = TG_pseudobulk.fillna(0)
            RE_pseudobulk = RE_pseudobulk.fillna(0)
            pd.DataFrame(adata_ATAC.var['gene_ids']).to_csv(
                'data/Peaks.txt', header=None, index=None)
            
            TG_pseudobulk.to_csv('data/TG_pseudobulk.tsv')
            RE_pseudobulk.to_csv('data/RE_pseudobulk.tsv')
            manifest["pseudobulk_columns"] = [str(x) for x in TG_pseudobulk.columns]
            save_manifest()

            from LingerGRN.preprocess import preprocess
            preprocess(TG_pseudobulk, RE_pseudobulk, GRNdir, genome, method, outdir)
            import LingerGRN.LINGER_tr as LINGER_tr
            LINGER_tr.training(GRNdir, method, outdir, activef, species='human')

            import LingerGRN.LL_net as LL_net
           
            LL_net.TF_RE_binding(GRNdir, adata_RNA, adata_ATAC, genome, method, outdir)
            LL_net.cis_reg(GRNdir, adata_RNA, adata_ATAC, genome, method, outdir)

        if args.mode in ("full", "from-trained"):
            import LingerGRN.LL_net as LL_net
          
            LL_net.trans_reg(GRNdir, method, outdir, genome)

        import LingerGRN.TF_activity as TF_activity_mod
        network = 'cell population'
        TF_activity = TF_activity_mod.regulon_sparse(
            outdir, adata_RNA, GRNdir, network, genome)
        TF_activity.to_csv(
            os.path.join(outdir, f"TF_activity_{network}.tsv.gz"),
            sep="\t", compression="gzip")

        manifest["tf_activity_shape"] = list(TF_activity.shape)
        manifest["output_sha256"] = {
            name: sha256(run_dir / "out" / name) for name in
            ["cell_population_trans_regulatory.txt", "TF_activity_cell population.tsv.gz"]
        }
        manifest["status"] = "completed"
        print("Completed. Outputs are in " + outdir, flush=True)
    except Exception as error:
        manifest["status"] = "failed"
        manifest["error"] = type(error).__name__ + ": " + str(error)
        raise
    finally:
        save_manifest()


if __name__ == "__main__":
    main()
