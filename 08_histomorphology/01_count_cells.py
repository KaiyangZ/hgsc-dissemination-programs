#!/usr/bin/env python
# coding: utf-8

import sys
from pathlib import Path
import numpy as np
import geopandas as gpd


IMMUNE_CLASSES = {"inflammatory", "macrophage_nucleus", "macrophage_cell"}


def remap_cell_types(cell_gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Collapse macrophage/inflammatory into 'immune'.

    Expects a column 'class_name' and returns/creates 'cell_type'.
    """
    if "class_name" not in cell_gdf.columns:
        raise ValueError("Expected column 'class_name' in the input GeoDataFrame.")

    cell_gdf = cell_gdf.copy()
    cell_gdf["cell_type"] = np.where(
        cell_gdf["class_name"].isin(IMMUNE_CLASSES),
        "immune",
        cell_gdf["class_name"],
    )
    return cell_gdf


def main(argv: list[str]) -> int:
    if len(argv) != 4:
        print(
            "Usage: 01_count_cells.py <slide_name> <cells_path.feather> <out_dir>",
            file=sys.stderr,
        )
        return 2

    slide_name = str(argv[1])
    cells_path = Path(argv[2])
    out_dir = Path(argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading cell gdf: {cells_path}")
    cell_gdf = gpd.read_feather(cells_path)

    # treat coordinates as pixel space; drop CRS metadata.
    cell_gdf = cell_gdf.copy()
    cell_gdf.crs = None

    # Remap to simplified cell_type labels used in the analysis
    cell_gdf = remap_cell_types(cell_gdf)

    # Count cells over the whole slide
    counts = (
        cell_gdf.groupby("cell_type")
        .size()
        .rename("n_cells")
        .sort_values(ascending=False)
    )

    out_path = out_dir / f"{slide_name}.csv"
    counts.to_csv(out_path, index=True)  # index holds the cell_type labels
    print(f"Wrote: {out_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

