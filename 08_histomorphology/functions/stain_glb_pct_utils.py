#!/usr/bin/env python
# coding: utf-8

import time
import hashlib
import logging
from typing import Optional, Tuple, List, Dict

import numpy as np
import pandas as pd
import openslide
from tdigest import TDigest
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor, as_completed

from .image_utils import (
    load_gdf,
    get_tissue_mask,
    get_nuclei_mask,
    remove_edge_artifacts,
    filter_tissue_components,
    generate_and_filter_rois,
)

from .stain_utils import get_stain_channels_batch, is_artifact_patch


def extract_patches_serial(
    slide_path: str,
    coords: List[Tuple[int, int, int, int]],
    nuc_path: Optional[str],
    min_frac: float,
    max_frac: float,
    bgt_thresh_low: int,
    bgt_thresh_high: int,
    atf_frac: float
) -> List[np.ndarray]:
    """
    Sequential extraction of patches with artifact/nuclei filtering.
    """
    use_nuc_filter = (nuc_path is not None) and (min_frac > 0 or max_frac < 1)

    if use_nuc_filter:
        nuc_gdf = load_gdf(nuc_path)
        nuc_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)
        try:
            nuc_index = nuc_gdf.sindex
        except Exception:
            nuc_index = None
    else:
        nuc_gdf, nuc_index = None, None

    patches: List[np.ndarray] = []
    with openslide.OpenSlide(slide_path) as slide:
        for x0, y0, w0, h0 in coords:
            img = slide.read_region((x0, y0), 0, (w0, h0)).convert('RGB')
            patch = np.array(img, dtype=np.uint8)

            if is_artifact_patch(
                patch,
                brightness_thresh_high=bgt_thresh_high,
                brightness_thresh_low=bgt_thresh_low,
                frac_thresh=atf_frac
            ):
                continue

            if use_nuc_filter and nuc_gdf is not None:
                mask = get_nuclei_mask(
                    roi_shape=(h0, w0),
                    full_bounds=(x0, y0, x0 + w0, y0 + h0),
                    nuc_gdf=nuc_gdf,
                    nuc_sindex=nuc_index
                )
                frac = mask.mean()
                if not (min_frac <= frac <= max_frac):
                    continue

            patches.append(patch)

    return patches


def _stable_seed_from_path(path: str) -> int:
    return int(hashlib.md5(path.encode("utf-8")).hexdigest()[:8], 16)


def _load_stain_matrix_he(m_path: str) -> np.ndarray:
    """
    Load a 3x2 H/E stain matrix from CSV and column-normalize it.
    Expects columns H1,H2,H3,E1,E2,E3 and exactly one row.
    """
    m_df = pd.read_csv(m_path)

    required = ['H1', 'H2', 'H3', 'E1', 'E2', 'E3']
    missing = [c for c in required if c not in m_df.columns]
    if missing:
        raise ValueError(f"Missing stain matrix columns in {m_path}: {missing}")

    if m_df.shape[0] != 1:
        raise ValueError(
            f"Expected exactly 1 row in stain matrix file, got {m_df.shape[0]}: {m_path}"
        )

    h = m_df.loc[0, ['H1', 'H2', 'H3']].to_numpy(dtype=float)
    e = m_df.loc[0, ['E1', 'E2', 'E3']].to_numpy(dtype=float)

    m = np.column_stack((h, e))
    norms = np.linalg.norm(m, axis=0, keepdims=True)
    if np.any(norms == 0):
        raise ValueError(f"Zero-norm stain vector in {m_path}")

    return m / norms


def process_one_slide(
    slide_info: Dict,
    patch_sizes: List[int],
    patches_per_slide: int,
    min_tissue_fraction: float,
    thumbnail_size: Tuple[int, int],
    patch_batch_size: int,
    sample_size: int,
    hist_bins: int,
    hist_range_H: Tuple[float, float],
    hist_range_E: Tuple[float, float],
    nuc_min_frac: float,
    nuc_max_frac: float,
    bgt_thresh_low: int,
    bgt_thresh_high: int,
    atf_frac: float
) -> Dict[int, Tuple[np.ndarray, np.ndarray, TDigest, TDigest]]:
    """
    Process one slide: generate ROIs and extract patches for each patch size,
    deconvolve and return H/E histograms and TDigests per patch size.
    """
    slide_path = slide_info['mrxs_path']
    m_path = slide_info['stain_mat_path']
    nuc_path = slide_info.get('nuc_gdf_path', None)
    area_path = slide_info.get('area_gdf_path', None)

    if area_path:
        area_gdf = load_gdf(area_path)
        area_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)
        area_gdf = area_gdf[area_gdf.geometry.is_valid].copy()
    else:
        area_gdf = None

    m = _load_stain_matrix_he(m_path)

    hist_H = {s: np.zeros(hist_bins, dtype=np.int64) for s in patch_sizes}
    hist_E = {s: np.zeros(hist_bins, dtype=np.int64) for s in patch_sizes}
    td_H = {s: TDigest() for s in patch_sizes}
    td_E = {s: TDigest() for s in patch_sizes}

    bin_edges_H = np.linspace(hist_range_H[0], hist_range_H[1], hist_bins + 1)
    bin_edges_E = np.linspace(hist_range_E[0], hist_range_E[1], hist_bins + 1)

    seed = _stable_seed_from_path(slide_path)
    rng = np.random.default_rng(seed)

    Wt, Ht = thumbnail_size
    with openslide.OpenSlide(slide_path) as slide:
        aspect = slide.dimensions[0] / slide.dimensions[1]
        if aspect > 1:
            Ht = int(Wt / aspect)
        else:
            Wt = int(Ht * aspect)

        thumb = np.array(slide.get_thumbnail((Wt, Ht)))
        tissue_thumb = get_tissue_mask(thumb, method='otsu')
        tissue_thumb = remove_edge_artifacts(tissue_thumb)
        tissue_thumb, _ = filter_tissue_components(tissue_thumb)

        for patch_size in patch_sizes:
            _, rois_level0 = generate_and_filter_rois(
                tissue_thumb,
                slide,
                thumb,
                roi_widths_level0=[patch_size],
                step_frac=1,
                min_tissue_fraction=min_tissue_fraction,
                area_gdf=area_gdf
            )

            if not rois_level0:
                continue

            sel = rng.choice(
                len(rois_level0),
                size=min(patches_per_slide, len(rois_level0)),
                replace=False
            )
            coords = [rois_level0[i] for i in sel]

            for i in range(0, len(coords), patch_batch_size):
                batch_coords = coords[i:i + patch_batch_size]

                patches = extract_patches_serial(
                    slide_path=slide_path,
                    coords=batch_coords,
                    nuc_path=nuc_path,
                    min_frac=nuc_min_frac,
                    max_frac=nuc_max_frac,
                    bgt_thresh_low=bgt_thresh_low,
                    bgt_thresh_high=bgt_thresh_high,
                    atf_frac=atf_frac
                )
                if not patches:
                    continue

                patch_arr = np.stack(patches, axis=0)
                Hb, Eb = get_stain_channels_batch(patch_arr, m)

                flatH = Hb.ravel()
                flatE = Eb.ravel()

                flatH = np.clip(flatH, hist_range_H[0], hist_range_H[1])
                flatE = np.clip(flatE, hist_range_E[0], hist_range_E[1])

                valid_H = flatH[np.isfinite(flatH)]
                valid_E = flatE[np.isfinite(flatE)]

                if valid_H.size:
                    h_counts, _ = np.histogram(valid_H, bins=bin_edges_H)
                    hist_H[patch_size] += h_counts

                    idx = rng.choice(
                        valid_H.size,
                        size=min(sample_size, valid_H.size),
                        replace=False
                    )
                    td_H[patch_size].batch_update(valid_H[idx])

                if valid_E.size:
                    e_counts, _ = np.histogram(valid_E, bins=bin_edges_E)
                    hist_E[patch_size] += e_counts

                    idx = rng.choice(
                        valid_E.size,
                        size=min(sample_size, valid_E.size),
                        replace=False
                    )
                    td_E[patch_size].batch_update(valid_E[idx])

                del patch_arr, Hb, Eb, patches

    return {s: (hist_H[s], hist_E[s], td_H[s], td_E[s]) for s in patch_sizes}


def _merge_tdigest_into_global(global_td: TDigest, local_td: TDigest) -> None:
    for centroid in local_td.centroids_to_list():
        global_td.update(centroid['m'], w=centroid['c'])


def _hybrid_percentile(
    hist: np.ndarray,
    td: TDigest,
    pct: float,
    centers: np.ndarray
) -> float:
    """
    Use histogram for interior percentiles and TDigest for tail percentiles.
    """
    if 5 <= pct <= 95:
        cdf = np.cumsum(hist, dtype=float)
        if cdf.size == 0 or cdf[-1] == 0:
            return np.nan
        cdf /= cdf[-1]
        return float(np.interp(pct / 100.0, cdf, centers))
    return float(td.percentile(pct))


def compute_global_percentiles(
    df: pd.DataFrame,
    patch_sizes: List[int],
    patches_per_slide: int = 50,
    pct_lo: float = 1,
    pct_hi: float = 99,
    min_tissue_fraction: float = 0.8,
    thumbnail_size: Tuple[int, int] = (1024, 1024),
    slide_workers: int = 4,
    patch_batch_size: int = 10,
    sample_size: int = 10000,
    hist_bins: int = 512,
    hist_range_H: Tuple[float, float] = (0.0, 5.0),
    hist_range_E: Tuple[float, float] = (0.0, 5.0),
    nuc_min_frac: float = 0.01,
    nuc_max_frac: float = 0.8,
    bgt_thresh_low: int = 10,
    bgt_thresh_high: int = 250,
    atf_frac: float = 0.8,
) -> Dict[int, Tuple[Tuple[float, float], Tuple[float, float]]]:
    """
    Parallelized across slides: compute cohort-level pixel-weighted percentiles
    for each patch size.

    Returns:
        dict: patch_size -> ((p_lo_H, p_hi_H), (p_lo_E, p_hi_E))
    """
    slide_infos = df.to_dict(orient='records')
    total = len(slide_infos)

    global_hist_H = {s: np.zeros(hist_bins, dtype=np.int64) for s in patch_sizes}
    global_hist_E = {s: np.zeros(hist_bins, dtype=np.int64) for s in patch_sizes}
    global_td_H = {s: TDigest() for s in patch_sizes}
    global_td_E = {s: TDigest() for s in patch_sizes}

    start = time.perf_counter()
    slide_count = 0

    with ProcessPoolExecutor(max_workers=slide_workers) as executor:
        futures = {
            executor.submit(
                process_one_slide,
                info,
                patch_sizes,
                patches_per_slide,
                min_tissue_fraction,
                thumbnail_size,
                patch_batch_size,
                sample_size,
                hist_bins,
                hist_range_H,
                hist_range_E,
                nuc_min_frac,
                nuc_max_frac,
                bgt_thresh_low,
                bgt_thresh_high,
                atf_frac
            ): info for info in slide_infos
        }

        for fut in tqdm(as_completed(futures), total=total, desc="Slides"):
            info = futures[fut]
            try:
                slide_res = fut.result()
            except Exception as e:
                logging.exception(
                    "Failed slide: %s ; error: %s",
                    info.get("mrxs_path", "NA"),
                    e
                )
                slide_count += 1
                continue

            slide_count += 1

            for s, (h, e, td_h, td_e) in slide_res.items():
                global_hist_H[s] += h
                global_hist_E[s] += e
                _merge_tdigest_into_global(global_td_H[s], td_h)
                _merge_tdigest_into_global(global_td_E[s], td_e)

            elapsed = time.perf_counter() - start
            eta = elapsed / slide_count * (total - slide_count) if slide_count > 0 else np.nan
            logging.info("Processed %d/%d slides (ETA ~%.0f s)", slide_count, total, eta)

    bin_edges_H = np.linspace(hist_range_H[0], hist_range_H[1], hist_bins + 1)
    centers_H = (bin_edges_H[:-1] + bin_edges_H[1:]) / 2

    bin_edges_E = np.linspace(hist_range_E[0], hist_range_E[1], hist_bins + 1)
    centers_E = (bin_edges_E[:-1] + bin_edges_E[1:]) / 2

    results = {}
    for s in patch_sizes:
        total_H = global_hist_H[s].sum()
        total_E = global_hist_E[s].sum()

        if total_H == 0 or total_E == 0:
            logging.warning("No valid pixels for patch size %s; returning NaN percentiles", s)
            results[s] = ((np.nan, np.nan), (np.nan, np.nan))
            continue

        p_lo_H = _hybrid_percentile(global_hist_H[s], global_td_H[s], pct_lo, centers_H)
        p_hi_H = _hybrid_percentile(global_hist_H[s], global_td_H[s], pct_hi, centers_H)

        p_lo_E = _hybrid_percentile(global_hist_E[s], global_td_E[s], pct_lo, centers_E)
        p_hi_E = _hybrid_percentile(global_hist_E[s], global_td_E[s], pct_hi, centers_E)

        p_lo_H = max(0.0, p_lo_H)
        p_lo_E = max(0.0, p_lo_E)

        results[s] = ((p_lo_H, p_hi_H), (p_lo_E, p_hi_E))

    return results

