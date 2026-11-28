#!/usr/bin/env python3

import sys
from pathlib import Path

import pandas as pd
import geopandas as gpd


def summarize_region(df, slide_name, region, interface_um):
    return {
        "slide_name": slide_name,
        "region": region,
        "interface_um": interface_um,
        "n_cells": len(df),
        "mean_eccentricity": df["eccentricity"].mean(),
        "mean_fractal_dimension": df["fractal_dimension"].mean(),
    }


def get_cell_class_col(joined_gdf):
    if "class_name_left" in joined_gdf.columns:
        return "class_name_left"
    if "class_name" in joined_gdf.columns:
        return "class_name"
    raise ValueError("Cannot find cell class column after spatial join.")


def read_cached_gdf(path):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Required cached file does not exist: {path}")

    gdf = gpd.read_feather(path)
    gdf.crs = None

    if len(gdf) > 0:
        gdf["geometry"] = gdf.geometry.buffer(0)
        gdf = gdf.loc[~gdf.geometry.is_empty].copy()

    return gdf


def main():
    if len(sys.argv) < 6:
        raise SystemExit("Usage: python 04_interface_morphology.py <slide_name> <cells.feather> <morphology.csv> <interface_cache_dir> <out_dir>")
    slide_name = str(sys.argv[1])
    cell_gdf_path = str(sys.argv[2])
    metric_path = str(sys.argv[3])
    cache_dir = Path(sys.argv[4])
    out_dir = Path(sys.argv[5])

    out_dir.mkdir(parents=True, exist_ok=True)

    interface_widths_um = [16, 32, 64]

    # ------------------------------------------------------------------
    # Load cached unique cancer/stroma areas
    # ------------------------------------------------------------------

    cancer_gdf = read_cached_gdf(
        cache_dir / f"{slide_name}_cancer_area.feather"
    )

    # ------------------------------------------------------------------
    # Load cells and nuclear shape metrics
    # ------------------------------------------------------------------

    cell_gdf = gpd.read_feather(cell_gdf_path)
    cell_gdf.crs = None

    nuc_shape = pd.read_csv(metric_path)

    cell_gdf = cell_gdf.merge(
        nuc_shape.drop(columns=["class_name"], errors="ignore"),
        on="id",
        how="inner"
    )

    # ------------------------------------------------------------------
    # Cells inside unique cancer area
    # ------------------------------------------------------------------

    cell_cancer_area = gpd.sjoin(
        cell_gdf,
        cancer_gdf,
        how="inner",
        predicate="within"
    )

    cls_col = get_cell_class_col(cell_cancer_area)

    neoplastic_cancer_all = cell_cancer_area.loc[
        cell_cancer_area[cls_col] == "neoplastic"
    ].drop_duplicates(subset="id").copy()

    # ------------------------------------------------------------------
    # Multiscale interface analysis
    # ------------------------------------------------------------------

    results = []

    for width_um in interface_widths_um:

        interface_path = (
            cache_dir /
            f"{slide_name}_cancerStroma_interface_pm{width_um}um.feather"
        )

        interface = read_cached_gdf(interface_path)

        cell_interface = gpd.sjoin(
            cell_gdf,
            interface,
            how="inner",
            predicate="within"
        )

        cls_col = get_cell_class_col(cell_interface)

        neoplastic_interface = cell_interface.loc[
            cell_interface[cls_col] == "neoplastic"
        ].drop_duplicates(subset="id").copy()

        neoplastic_cancer_non_interface = neoplastic_cancer_all.loc[
            ~neoplastic_cancer_all["id"].isin(neoplastic_interface["id"])
        ].copy()

        results.append(summarize_region(
            neoplastic_cancer_non_interface,
            slide_name,
            "cancer_cell_inside_cancer_area_excluding_interface",
            width_um
        ))

        results.append(summarize_region(
            neoplastic_interface,
            slide_name,
            "cancer_cell_at_interface",
            width_um
        ))

    summary = pd.DataFrame(results)

    summary.to_csv(
        out_dir / f"{slide_name}_nuclear_shape_summary_multiscale_interfaces.csv",
        index=False
    )


if __name__ == "__main__":
    main()

