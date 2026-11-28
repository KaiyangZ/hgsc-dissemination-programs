#!/usr/bin/env python
# coding: utf-8

import os
import sys
import atexit
import multiprocessing
from functools import lru_cache

import numpy as np
import pandas as pd
import geopandas as gpd
import openslide

from shapely.geometry import box
from shapely.affinity import translate

from skimage.draw import polygon as sk_polygon
from skimage.filters import gaussian, laplace
from skimage.measure import label, regionprops, regionprops_table
from skimage.morphology import remove_small_objects

from functions.image_utils import (
    get_tissue_mask,
    generate_and_filter_rois,
    remove_edge_artifacts,
    filter_tissue_components,
    get_area_mask,
)
from functions.stain_utils import get_stain_channels


# =========================================================
# Worker globals
# =========================================================
worker_slide = None
worker_area_gdf = None
worker_nuc_gdf = None
worker_area_sindex = None
worker_nuc_sindex = None
global_percentiles = None
global_stain_matrix = None
global_pixel_to_um = None


# =========================================================
# I/O helpers
# =========================================================
@lru_cache(maxsize=256)
def read_region_cached(x_start, y_start, width, height, level):
    region = worker_slide.read_region((x_start, y_start), level, (width, height)).convert("RGB")
    return np.array(region)


def scale_to_global(H, E, H_pcts, E_pcts):
    p1_H, p99_H = H_pcts
    p1_E, p99_E = E_pcts

    Hs = (H - p1_H) / (p99_H - p1_H + 1e-8)
    Es = (E - p1_E) / (p99_E - p1_E + 1e-8)

    return np.clip(Hs, 0, 1), np.clip(Es, 0, 1)


# =========================================================
# Feature helpers
# =========================================================
def robust_entropy_from_vals(vals, n_bins=32):
    vals = np.asarray(vals, dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return np.nan

    vmin = vals.min()
    vmax = vals.max()
    if vmax <= vmin:
        return 0.0

    hist, _ = np.histogram(vals, bins=n_bins, range=(vmin, vmax), density=False)
    total = hist.sum()
    if total == 0:
        return np.nan

    p = hist / total
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p)))


def quantify_relative_dark_patches_local(H_local, nuc_mask, rel_q=0.90, min_patch_size=5):
    vals = H_local[nuc_mask]
    if vals.size == 0:
        return {
            "patch_count_rel": np.nan,
            "patch_frac_rel": np.nan,
            "largest_patch_frac_rel": np.nan,
            "patch_area_cv_rel": np.nan,
            "patch_solidity_median_rel": np.nan,
            "rel_threshold": np.nan,
        }

    nuc_area = int(nuc_mask.sum())
    if nuc_area == 0:
        return {
            "patch_count_rel": np.nan,
            "patch_frac_rel": np.nan,
            "largest_patch_frac_rel": np.nan,
            "patch_area_cv_rel": np.nan,
            "patch_solidity_median_rel": np.nan,
            "rel_threshold": np.nan,
        }

    if nuc_area < min_patch_size:
        th = np.quantile(vals, rel_q)
        return {
            "patch_count_rel": 0,
            "patch_frac_rel": 0.0,
            "largest_patch_frac_rel": 0.0,
            "patch_area_cv_rel": 0.0,
            "patch_solidity_median_rel": np.nan,
            "rel_threshold": float(th),
        }

    th = np.quantile(vals, rel_q)

    patch_mask = nuc_mask & (H_local >= th)
    patch_mask = remove_small_objects(patch_mask, min_size=min_patch_size)

    if not patch_mask.any():
        return {
            "patch_count_rel": 0,
            "patch_frac_rel": 0.0,
            "largest_patch_frac_rel": 0.0,
            "patch_area_cv_rel": 0.0,
            "patch_solidity_median_rel": np.nan,
            "rel_threshold": float(th),
        }

    lbl = label(patch_mask)
    props = regionprops_table(lbl, properties=("area", "solidity"))
    df = pd.DataFrame(props)

    if df.empty:
        return {
            "patch_count_rel": 0,
            "patch_frac_rel": 0.0,
            "largest_patch_frac_rel": 0.0,
            "patch_area_cv_rel": 0.0,
            "patch_solidity_median_rel": np.nan,
            "rel_threshold": float(th),
        }

    total_patch_area = float(df["area"].sum())
    largest_patch_area = float(df["area"].max())

    if len(df) > 1 and df["area"].mean() > 0:
        patch_area_cv = float(df["area"].std(ddof=1) / (df["area"].mean() + 1e-8))
    else:
        patch_area_cv = 0.0

    return {
        "patch_count_rel": int(len(df)),
        "patch_frac_rel": float(total_patch_area / nuc_area),
        "largest_patch_frac_rel": float(largest_patch_area / nuc_area),
        "patch_area_cv_rel": patch_area_cv,
        "patch_solidity_median_rel": float(df["solidity"].median()),
        "rel_threshold": float(th),
    }


# =========================================================
# Core extractor
# =========================================================
def extract_patch_chromatin_features(
    H_channel,
    nuclei_lbl,
    cell_type_map=None,
    smooth_sigma=0.5,
    abs_dark_threshold=0.85,
    rel_q=0.90,
    min_patch_size=5,
    sat_high=0.98,
    min_nucleus_area=20,
    entropy_bins=32,
):
    H = H_channel.astype(float, copy=False)

    if smooth_sigma and smooth_sigma > 0:
        H_smooth = gaussian(H, sigma=smooth_sigma, preserve_range=True)
    else:
        H_smooth = H

    lap_img = laplace(H_smooth)

    rows = []
    props = regionprops(nuclei_lbl)

    for prop in props:
        nid = int(prop.label)
        nuc_area = int(prop.area)

        if nuc_area < min_nucleus_area:
            continue

        minr, minc, maxr, maxc = prop.bbox
        lbl_crop = nuclei_lbl[minr:maxr, minc:maxc]
        H_crop = H_smooth[minr:maxr, minc:maxc]
        lap_crop = lap_img[minr:maxr, minc:maxc]

        nuc_mask = (lbl_crop == nid)
        vals = H_crop[nuc_mask]
        if vals.size == 0:
            continue

        lap_vals = lap_crop[nuc_mask]

        row = {
            "nucleus_id": nid,
            "cell_type": cell_type_map.get(nid, "unknown") if cell_type_map is not None else "unknown",
            "nucleus_area": nuc_area,
            "mean_H": float(vals.mean()),
            "median_H": float(np.median(vals)),
            "std_H": float(vals.std()),
            "iqr_H": float(np.quantile(vals, 0.75) - np.quantile(vals, 0.25)),
            "p90_H": float(np.quantile(vals, 0.90)),
            "p95_H": float(np.quantile(vals, 0.95)),
            "frac_dark_abs": float(np.mean(vals >= abs_dark_threshold)),
            "sat_frac_high": float(np.mean(vals >= sat_high)),
            "entropy_H": float(robust_entropy_from_vals(vals, n_bins=entropy_bins)),
            "laplacian_var": float(np.var(lap_vals)) if lap_vals.size else np.nan,
        }

        row.update(
            quantify_relative_dark_patches_local(
                H_local=H_crop,
                nuc_mask=nuc_mask,
                rel_q=rel_q,
                min_patch_size=min_patch_size,
            )
        )

        rows.append(row)

    if not rows:
        return pd.DataFrame()

    return pd.DataFrame(rows)


def aggregate_chromatin_features_by_celltype(chrom_df):
    if chrom_df.empty:
        return pd.DataFrame(columns=[
            "cell_type",
            "nuclei_count",
            "nucleus_area_mean",
            "mean_H_mean",
            "median_H_mean",
            "std_H_mean",
            "iqr_H_mean",
            "p90_H_mean",
            "p95_H_mean",
            "frac_dark_abs_mean",
            "sat_frac_high_mean",
            "entropy_H_mean",
            "laplacian_var_mean",
            "patch_count_rel_mean",
            "patch_frac_rel_mean",
            "largest_patch_frac_rel_mean",
            "patch_area_cv_rel_mean",
            "patch_solidity_median_rel_mean",
            "rel_threshold_mean",
        ])

    return (
        chrom_df
        .groupby("cell_type")
        .agg(
            nuclei_count=("cell_type", "count"),
            nucleus_area_mean=("nucleus_area", "mean"),
            mean_H_mean=("mean_H", "mean"),
            median_H_mean=("median_H", "mean"),
            std_H_mean=("std_H", "mean"),
            iqr_H_mean=("iqr_H", "mean"),
            p90_H_mean=("p90_H", "mean"),
            p95_H_mean=("p95_H", "mean"),
            frac_dark_abs_mean=("frac_dark_abs", "mean"),
            sat_frac_high_mean=("sat_frac_high", "mean"),
            entropy_H_mean=("entropy_H", "mean"),
            laplacian_var_mean=("laplacian_var", "mean"),
            patch_count_rel_mean=("patch_count_rel", "mean"),
            patch_frac_rel_mean=("patch_frac_rel", "mean"),
            largest_patch_frac_rel_mean=("largest_patch_frac_rel", "mean"),
            patch_area_cv_rel_mean=("patch_area_cv_rel", "mean"),
            patch_solidity_median_rel_mean=("patch_solidity_median_rel", "mean"),
            rel_threshold_mean=("rel_threshold", "mean"),
        )
        .reset_index()
    )


# =========================================================
# ROI worker
# =========================================================
def process_roi_worker(
    roi_coords,
    stroma_class="areastroma",
    cancer_class="area_cin",
    smooth_sigma=0.5,
    abs_dark_threshold=0.85,
    rel_q=0.90,
    min_patch_size=5,
    sat_high=0.98,
    min_nucleus_area=20,
    entropy_bins=32,
):
    try:
        x, y, w, h = roi_coords
        roi_poly = box(x, y, x + w, y + h)
        roi_shape = (h, w)

        stroma_mask_area, cancer_mask_area = get_area_mask(
            roi_poly,
            roi_shape,
            stroma_class,
            cancer_class,
            worker_area_gdf,
            worker_area_sindex,
        )
        stroma_ratio_area = np.sum(stroma_mask_area) / (w * h)
        cancer_ratio_area = np.sum(cancer_mask_area) / (w * h)

        rgb = read_region_cached(x, y, w, h, level=0)

        H, E = get_stain_channels(rgb, global_stain_matrix)

        rec = min(global_percentiles, key=lambda r: abs(r["patch_size"] - w))
        H_pcts = (rec["p1_H"], rec["p99_H"])
        E_pcts = (rec["p1_E"], rec["p99_E"])

        H, E = scale_to_global(H, E, H_pcts, E_pcts)

        idxs = list(worker_nuc_sindex.intersection(roi_poly.bounds))
        nuclei = worker_nuc_gdf.iloc[idxs]
        nuclei = nuclei[nuclei.within(roi_poly)]

        if nuclei.empty:
            return None

        nuclei_mask = np.zeros(roi_shape, dtype=np.int32)

        for nid, row in nuclei.iterrows():
            local = translate(row.geometry, xoff=-x, yoff=-y)
            if local.is_empty:
                continue

            if local.geom_type == "Polygon":
                polys = [local]
            elif local.geom_type == "MultiPolygon":
                polys = list(local.geoms)
            else:
                continue

            for poly in polys:
                xs, ys = poly.exterior.coords.xy
                rr, cc = sk_polygon(np.asarray(ys), np.asarray(xs), roi_shape)
                nuclei_mask[rr, cc] = int(nid)

                for ring in poly.interiors:
                    xh, yh = ring.coords.xy
                    rrh, cch = sk_polygon(np.asarray(yh), np.asarray(xh), roi_shape)
                    nuclei_mask[rrh, cch] = 0

        if not np.any(nuclei_mask > 0):
            return None

        cell_type_map = nuclei["cell_type"].to_dict()

        chrom_df = extract_patch_chromatin_features(
            H_channel=H,
            nuclei_lbl=nuclei_mask,
            cell_type_map=cell_type_map,
            smooth_sigma=smooth_sigma,
            abs_dark_threshold=abs_dark_threshold,
            rel_q=rel_q,
            min_patch_size=min_patch_size,
            sat_high=sat_high,
            min_nucleus_area=min_nucleus_area,
            entropy_bins=entropy_bins,
        )

        if chrom_df.empty:
            return None

        chrom_stats = aggregate_chromatin_features_by_celltype(chrom_df)
        chrom_stats["grid_um"] = w * global_pixel_to_um
        chrom_stats["grid_px"] = w
        chrom_stats["grid_x"] = x
        chrom_stats["grid_y"] = y
        chrom_stats["stroma_ratio"] = stroma_ratio_area
        chrom_stats["cancer_ratio"] = cancer_ratio_area

        return chrom_stats

    except Exception as e:
        print(f"Error processing ROI {roi_coords}: {e}")
        return None


# =========================================================
# Worker init
# =========================================================
def init_worker(slide_path, area_gdf, nuc_gdf, percentiles_list, stain_matrix, pixel_to_um):
    global worker_slide, worker_area_gdf, worker_nuc_gdf
    global worker_area_sindex, worker_nuc_sindex
    global global_percentiles, global_stain_matrix, global_pixel_to_um

    worker_slide = openslide.OpenSlide(slide_path)
    worker_area_gdf = area_gdf.copy()
    worker_nuc_gdf = nuc_gdf.copy()

    worker_area_sindex = worker_area_gdf.sindex
    worker_nuc_sindex = worker_nuc_gdf.sindex

    global_percentiles = percentiles_list
    global_stain_matrix = stain_matrix
    global_pixel_to_um = pixel_to_um

    atexit.register(lambda: worker_slide.close())


# =========================================================
# Main
# =========================================================
def main():
    if len(sys.argv) < 7:
        raise SystemExit("Usage: python 08_nuclear_texture.py <slide_name> <slide_path> <nuclei.feather> <areas.feather> <stain_matrix.csv> <out_dir> [global_percentiles.csv]")
    slide_name = str(sys.argv[1])
    slide_path = str(sys.argv[2])
    nuc_gdf_path = str(sys.argv[3])
    area_gdf_path = str(sys.argv[4])
    stain_mat_path = str(sys.argv[5])
    out_dir = str(sys.argv[6])

    slide = openslide.OpenSlide(slide_path)

    nuc_gdf = gpd.read_feather(nuc_gdf_path)
    nuc_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)
    nuc_gdf["cell_type"] = np.where(
        nuc_gdf["class_name"].isin(["inflammatory", "macrophage_nucleus", "macrophage_cell"]),
        "immune",
        nuc_gdf["class_name"],
    )
    nuc_gdf = nuc_gdf.reset_index(drop=True)

    area_gdf = gpd.read_feather(area_gdf_path)
    area_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)

    thumbnail_size = (1024, 1024)
    thumb_w, thumb_h = thumbnail_size
    aspect_ratio = slide.dimensions[0] / slide.dimensions[1]

    if aspect_ratio > 1:
        thumb_h = int(thumb_w / aspect_ratio)
    else:
        thumb_w = int(thumb_h * aspect_ratio)

    thumbnail = slide.get_thumbnail((thumb_w, thumb_h))
    thumbnail = np.array(thumbnail)

    tissue_mask_thumb = get_tissue_mask(thumbnail, method="otsu", morph_kernel_size=0)
    tissue_mask_thumb = remove_edge_artifacts(tissue_mask_thumb, connectivity=8)
    tissue_mask_flt, large_components = filter_tissue_components(tissue_mask_thumb, area_threshold=0)

    pixel_to_um = float(slide.properties.get("openslide.mpp-x"))

    grid_widths_um = [256]
    grid_widths_px = np.array(grid_widths_um) / pixel_to_um
    step_frac = 1
    min_tissue_fraction = 0.01

    _, rois_level0 = generate_and_filter_rois(
        tissue_mask_thumb,
        slide,
        thumbnail,
        roi_widths_level0=grid_widths_px,
        step_frac=step_frac,
        min_tissue_fraction=min_tissue_fraction,
    )

    stain_mat_df = pd.read_csv(stain_mat_path)
    H_vec = stain_mat_df[["H1", "H2", "H3"]].values.flatten()
    E_vec = stain_mat_df[["E1", "E2", "E3"]].values.flatten()

    stain_mat = np.column_stack((H_vec, E_vec))
    stain_mat = stain_mat / np.linalg.norm(stain_mat, axis=0, keepdims=True)

    pct_df = pd.read_csv(
        sys.argv[7] if len(sys.argv) > 7 else "results/08_histomorphology/int/global_percentiles.csv"
    )
    percentiles_list = pct_df.to_dict("records")

    tasks = [(x, y, w, h) for (x, y, w, h) in rois_level0]

    num_workers = 8
    pool = multiprocessing.Pool(
        processes=num_workers,
        initializer=init_worker,
        initargs=(slide_path, area_gdf, nuc_gdf, percentiles_list, stain_mat, pixel_to_um),
    )

    results = pool.map(process_roi_worker, tasks)
    pool.close()
    pool.join()

    dfs = [r for r in results if r is not None]
    if dfs:
        final_df = pd.concat(dfs, ignore_index=True)
        os.makedirs(out_dir, exist_ok=True)
        final_df.to_csv(os.path.join(out_dir, f"{slide_name}.csv"), index=False)
    else:
        print(f"No valid ROI chromatin features computed for {slide_name}.csv")


if __name__ == "__main__":
    main()


