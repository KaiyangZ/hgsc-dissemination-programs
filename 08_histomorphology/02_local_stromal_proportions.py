#!/usr/bin/env python
# coding: utf-8
"""
Local neighborhood cell density (slide-level)

This script computes, for each requested radius r, the following slide-level summary:

  prop_mean_center_avg
   - For each center cell i, compute a local composition proportion:
       p_i(r) = n_i(r) / t_i(r)
     where t_i(r) is the number of ALL cells (any type) within radius r,
     excluding the center cell itself.
   - Report the mean of p_i(r) across centers (ignoring centers with t_i(r)=0).

Geometry / coordinate system:
- We treat all geometry coordinates as planar pixel coordinates.
- Distances are Euclidean in pixel units.
- Radii are provided in microns and converted to pixels using slide microns-per-pixel (mpp).
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy.spatial import cKDTree


def local_cell_density_slide(
    gdf: gpd.GeoDataFrame,
    center_class: str,
    neighbor_class: str,
    radii_px: np.ndarray,
    *,
    cell_type_col: str = "cell_type",
    geometry_col: str = "geometry",
    exclude_self: bool = True,
    ddof: int = 0,
) -> pd.DataFrame:
    """
    Compute slide-level local neighborhood statistics for neighbor_class around center_class.

    Parameters
    ----------
    gdf
        GeoDataFrame containing cell geometries and a cell type column.
        Geometry must be Polygon/MultiPolygon or Point-like; centroids are computed and used.
        Coordinates must be in planar pixel space (not lon/lat degrees).

    center_class
        Value in gdf[cell_type_col] defining which cells are treated as "centers".

    neighbor_class
        Value in gdf[cell_type_col] defining which cells are counted as "neighbors".

    radii_px
        1D array-like of radii in PIXELS. Each radius defines a neighborhood size.

    cell_type_col
        Column name containing cell type labels.

    geometry_col
        Geometry column name.

    exclude_self
        If True and center_class == neighbor_class, subtract 1 from each neighbor count
        to exclude the center cell itself from neighbor counts.

        Note: the denominator t_i(r) (all cells within radius) always excludes the center cell.

    ddof
        Delta degrees of freedom for std. ddof=0 reports population std (default).
        ddof=1 reports sample std.

    Returns
    -------
    DataFrame with one row per radius, columns:
        - center_class, neighbor_class, radius_px
        - n_centers_used
        - prop_mean_center_avg

    Statistical definitions
    -----------------------
    Let i index center cells. For radius r:

      n_i(r) = # neighbor_class cells within r of center i.
      t_i(r) = # all cells (any type) within r of center i, excluding center i itself.

      prop_mean_center_avg(r) = mean_i [ n_i(r) / t_i(r) ] over centers with t_i(r) > 0

    """

    # ---- basic validation ----
    if not isinstance(gdf, gpd.GeoDataFrame):
        raise TypeError("gdf must be a GeoDataFrame.")
    if geometry_col not in gdf.columns or cell_type_col not in gdf.columns:
        raise ValueError(f"gdf must contain columns '{geometry_col}' and '{cell_type_col}'.")

    radii_px = np.asarray(radii_px, dtype=float)
    if radii_px.ndim != 1 or radii_px.size == 0:
        raise ValueError("radii_px must be a non-empty 1D array of radii in pixels.")
    if np.any(radii_px <= 0):
        raise ValueError("All radii_px must be > 0.")

    # ---- ensure planar semantics: drop CRS metadata without transforming coordinates ----
    # For pixel-space geometry, CRS is meaningless.
    gdf = gdf.copy()
    gdf.crs = None

    # We only use centroids for distance calculations (KDTree requires point coordinates).
    cent = gdf[geometry_col].centroid
    all_coords = np.column_stack([cent.x.to_numpy(), cent.y.to_numpy()])

    cell_types = gdf[cell_type_col].to_numpy()

    center_mask = (cell_types == center_class)
    neighbor_mask = (cell_types == neighbor_class)

    n_centers = int(center_mask.sum())
    n_neighbors_total = int(neighbor_mask.sum())

    # If either group is absent, return NaNs for requested radii.
    if n_centers == 0 or n_neighbors_total == 0:
        return pd.DataFrame([{
            "center_class": center_class,
            "neighbor_class": neighbor_class,
            "radius_px": float(r),
            "n_centers_used": n_centers,
            "prop_mean_center_avg": np.nan,
            "frac_centers_with_nonzero_total": np.nan,
        } for r in radii_px])

    center_coords = all_coords[center_mask]
    neighbor_coords = all_coords[neighbor_mask]

    # ---- build KD-trees once per slide ----
    tree_all = cKDTree(all_coords)
    tree_neighbor = cKDTree(neighbor_coords)

    out_rows = []
    for r in radii_px:
        # Query neighbor indices for each center within radius r
        neigh_list = tree_neighbor.query_ball_point(center_coords, r=r)
        n_i = np.fromiter((len(idx) for idx in neigh_list), dtype=int, count=len(neigh_list))

        # Exclude the center itself from neighbor counts if the classes match
        if exclude_self and center_class == neighbor_class:
            n_i = np.clip(n_i - 1, 0, None)

        # Query all-cell indices for each center within radius r
        all_list = tree_all.query_ball_point(center_coords, r=r)
        t_i = np.fromiter((len(idx) for idx in all_list), dtype=int, count=len(all_list))

        # Always exclude the center cell itself from total counts
        t_i = np.clip(t_i - 1, 0, None)

        # Per-center proportions (mean-of-ratios definition)
        p_i = np.full_like(t_i, np.nan, dtype=float)
        ok = (t_i > 0)
        if np.any(ok):
            p_i[ok] = n_i[ok] / t_i[ok]
            prop_center_avg = float(np.nanmean(p_i))
            frac_nonzero = float(ok.mean())

        else:
            prop_center_avg = np.nan
            frac_nonzero = 0.0

        out_rows.append({
            "center_class": center_class,
            "neighbor_class": neighbor_class,
            "radius_px": float(r),
            "n_centers_used": int(n_centers),

            "prop_mean_center_avg": prop_center_avg,

            "frac_centers_with_nonzero_total": frac_nonzero 
        })

    return pd.DataFrame(out_rows)


def remap_cell_types(cell_gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    collapse macrophage/inflammatory into 'immune'.

    Expects a column 'class_name' and returns/creates 'cell_type'.
    """
    if "class_name" not in cell_gdf.columns:
        raise ValueError("Expected column 'class_name' in the input GeoDataFrame.")

    cell_gdf = cell_gdf.copy()
    cell_gdf["cell_type"] = np.where(
        cell_gdf["class_name"].isin(["inflammatory", "macrophage_nucleus", "macrophage_cell"]),
        "immune",
        cell_gdf["class_name"],
    )
    return cell_gdf


def main(argv: list[str]) -> int:
    """
    CLI usage
    ---------
    python 02_local_stromal_proportions.py <slide_name> <cells_path> <out_dir> [mpp] [radii_um...]

    Required
    --------
    slide_name : str
        Identifier used in output filenames.
    cells_path : str
        Path to GeoDataFrame feather file with cell polygons and class labels.
    out_dir : str
        Output directory.

    Optional
    --------
    mpp : float
        Microns per pixel.
    radii_um : list[float]
        Radii in microns. If not provided, defaults to [16, 32, 64, 128, 256].

    Notes
    -----
    - This script produces one CSV per (center_class, neighbor_class) pair.
    - All radii are converted from microns -> pixels before KDTree querying.
    """
    if len(argv) < 4:
        print(main.__doc__)
        return 2

    slide_name = str(argv[1])
    cells_path = str(argv[2])
    out_dir = Path(argv[3]).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if len(argv) >= 5:
        pixel_to_um = float(argv[4])
    else:
        pixel_to_um = 0.242534722222222  # float( slide.properties.get('openslide.mpp-x'))

    # Default radii (microns), overridable from CLI
    if len(argv) >= 6:
        radii_um = np.array([float(x) for x in argv[5:]], dtype=float)
    else:
        radii_um = np.array([16, 32, 64, 128, 256], dtype=float)

    radii_px = radii_um / pixel_to_um

    print("reading cell gdf...")
    cell_gdf = gpd.read_feather(cells_path)

    # treat coordinates as pixel space; drop CRS metadata.
    cell_gdf.crs = None

    # Remap to simplified cell_type labels used in the analysis
    cell_gdf = remap_cell_types(cell_gdf)

    # Define the center/neighbor pairs
    pairs = [
        ("neoplastic", "connective", "stm_cnc"),
        ("connective", "neoplastic", "cnc_stm")
    ]

    for center_class, neighbor_class, tag in pairs:
        df = local_cell_density_slide(
            cell_gdf,
            center_class=center_class,
            neighbor_class=neighbor_class,
            radii_px=radii_px,
            exclude_self=True,
            ddof=0,  # population std; set ddof=1 for sample std
        )

        # Also keep radii in microns for readability
        df["radius_um"] = df["radius_px"] * pixel_to_um

        out_path = out_dir / f"{slide_name}-{tag}.csv"
        df.to_csv(out_path, index=False)
        print("wrote:", out_path)

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

