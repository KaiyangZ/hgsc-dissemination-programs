"""Stain-matrix estimation, artifact filtering and H/E channel extraction.

Single-image, batch and H/E-ordering deconvolution.
"""

import logging
import math
import multiprocessing
import os
from typing import List, Optional, Tuple

import cv2
import geopandas as gpd
import numpy as np
import openslide
import pandas as pd
from shapely.affinity import translate
from shapely.geometry import box
from skimage.draw import polygon as sk_polygon

from .image_utils import get_nuclei_mask, get_tissue_mask, load_gdf


# globals for worker processes
_slide = None
_nuc_gdf = None
_nuc_index = None
_min_nuc_frac = None
_max_nuc_frac = None
_bgt_thresh_low = None
_bgt_thresh_high = None
_atf_frac = None


def sample_tissue_coords(tissue_mask:np.ndarray,
                         thumb_patch_size: int = 8,
                         tissue_threshold: float=0.8,
                         patches_per_slide: int = 100,
                         candidate_factor: int =2,
                         rng: np.random.Generator = None) -> np.ndarray:
    """
    Sample candidate patch coordinates from the thumbnail tissue mask.

    An integral image is used to rapidly compute the tissue fraction in each
    candidate patch window, and only those patches with a tissue fraction above
    tissue_threshold are kept.

    Parameters
    ----------
        tissue_mask (np.ndarray): Boolean tissue mask of the thumbnail
        thumb_patch_size (int): candidate patch size in thumbnail pixels
        tissue_threshold (float): minimum tissue fraction required
        patches_per_slide (int): maximum number of patches to sample
        candidate_factor (int): oversampling factor

    Returns
    -------
        coords (np.ndarray): array of (row, col) coordinates in thumbnail space.
    """
    H, W = tissue_mask.shape
    # integral image for fast window sum
    integral = cv2.integral(tissue_mask.astype(np.float32))  # (H+1, W+1)

    valid_h = H - thumb_patch_size + 1
    valid_w = W - thumb_patch_size + 1
    if valid_h <= 0 or valid_w <= 0:
        logging.warning("Thumbnail smaller than patch size.")
        return np.empty((0, 2), dtype=int)

    # sum tissue in each possible patch
    patch_sum = (
        integral[thumb_patch_size:H+1, thumb_patch_size:W+1]
        - integral[:valid_h, thumb_patch_size:W+1]
        - integral[thumb_patch_size:H+1, :valid_w]
        + integral[:valid_h, :valid_w]
    )
    patch_mean = patch_sum / (thumb_patch_size * thumb_patch_size)

    # generate non-overlapping grid of top-left corners
    rows = np.arange(0, valid_h, thumb_patch_size)
    cols = np.arange(0, valid_w, thumb_patch_size)
    grid = np.array([[r, c] for r in rows for c in cols], dtype=int)

    # filter by tissue fraction
    mask_vals = patch_mean[grid[:, 0], grid[:, 1]]
    candidates = grid[mask_vals > tissue_threshold]

    if candidates.size == 0:
        logging.warning("No candidate tissue patches found.")
        return np.empty((0, 2), dtype=int)

    # oversample by candidate_factor, then trim to patches_per_slide
    max_candidates = min(len(candidates), patches_per_slide * candidate_factor)
    if rng is None:
        rng = np.random.default_rng()
    order = rng.permutation(len(candidates) )
    selected = candidates[order[:max_candidates]]
    return selected


def convert_thumb_to_level0(coord_thumb: Tuple[int, int],
                            thumb_dims: Tuple [int, int],
                            full_dims: Tuple[int, int],
                            patch_size_thumb: int) -> Tuple[int, int, int, int]:
    """
    Convert a coordinates from thumbnail space to level-0 slide coordinates.

    The function uses the scaling factors between the thumbnail and the full-resolution slide.

    Parameters
    ----------
        coord_thumb (tuple): (row, col) coordinate in thumbnail space
        thumb_dims (tuple): (thumbnail_width, thumbnail_height)
        full_dims (tuple): (width, height) at level-0 coordinates
        patch_size_thumb (int): patch size in thumbnail pixels

    Returns
    -------
        tuple: (x0, y0, patch_width0, patch_height0) in level-0 coordinates.
    """
    # get full resolution and thumbnail dimensions
    W0, H0 = full_dims
    Wt, Ht = thumb_dims

    # calculate scale factors
    scale_x = W0 / float(Wt)
    scale_y = H0 / float(Ht)
    y_t, x_t = coord_thumb

    # determine the patch dimensions in level-0
    x0 = int(round(x_t * scale_x))
    y0 = int(round(y_t * scale_y))
    w0 = int(round(patch_size_thumb * scale_x))
    h0 = int(round(patch_size_thumb * scale_y))

    # clamp to slide bounds
    x0 = max(0, min(x0, W0 - 1))
    y0 = max(0, min(y0, H0 - 1))
    w0 = min(w0, W0 - x0)
    h0 = min(h0, H0 - y0)
    return x0, y0, w0, h0


def filter_coords_region(
    slide_dims: Tuple[int, int],
    coords_thumb: np.ndarray,
    thumb_dims: Tuple[int, int],
    patch_size_thumb: int,
    area_unwanted: Optional[gpd.GeoDataFrame]
) -> List[Tuple[int, int, int, int]]:
    """Convert coords and drop those overlapping unwanted regions."""
    full_dims = slide_dims
    converted = []
    if area_unwanted is not None:
        try:
            idx = area_unwanted.sindex
        except Exception:
            logging.warning("Spatial index unavailable; skipping unwanted-region filtering.")
            idx = None

    for coord in coords_thumb:
        x0, y0, w0, h0 = convert_thumb_to_level0(coord, thumb_dims, full_dims, patch_size_thumb)
        patch_box = box(x0, y0, x0 + w0, y0 + h0)
        if area_unwanted is not None and idx is not None:
            hits = list(idx.intersection(patch_box.bounds))
            if hits and area_unwanted.geometry.iloc[hits].intersects(patch_box).any():
                continue
        converted.append((x0, y0, w0, h0))
    return converted


def is_artifact_patch(patch: np.ndarray,
                      brightness_thresh_low: int=30,
                      brightness_thresh_high: int=220,
                      frac_thresh: float = 0.2) -> bool:
    """
    Check if a patch contains artifacts (e.g., too bright or too dark regions).

    Parameters
    ----------
        patch: RGB patch as a numpy array (H, W, 3)
        brightness_thresh_low: lower brightness threshold for artifact detection
        brightness_thresh_high: upper brightness threshold for artifact detection

    Return
    ------
        True if the patch contains artifacts, False otherwise
    """

    # convert the patch to grayscale
    gray = cv2.cvtColor(patch, cv2.COLOR_RGB2GRAY)
    # check if the patch contains too many bright or dark pixels
    fraction_bright = np.mean(gray > brightness_thresh_high)
    fraction_dark = np.mean(gray < brightness_thresh_low)
    if fraction_bright > frac_thresh or fraction_dark > frac_thresh:
        return True
    return False



# H/E channel extraction
def get_stain_channels_batch(images, stain_matrix):
    """
    Batch-color deconvolution to extract Hematoxylin (H) and Eosin (E) channels.

    Parameters
    ----------
    images : np.ndarray
        Input RGB images, either shape (H, W, 3) or (N, H, W, 3), dtype uint8 or float.
    stain_matrix : np.ndarray
        3x2 or 3x3 matrix: columns correspond to stain vectors (H, E, optional residual) in OD space.

    Returns
    -------
    H_batch : np.ndarray
        Hematoxylin channel(s), shape (H, W) or (N, H, W).
    E_batch : np.ndarray
        Eosin channel(s), shape (H, W) or (N, H, W).
    """
    # Ensure float32
    imgs = images.astype(np.float32)

    # Handle single image by adding batch dimension
    single = False
    if imgs.ndim == 3:
        imgs = imgs[np.newaxis, ...]
        single = True

    N, H, W, C = imgs.shape
    assert C == 3, "Input must have 3 channels (RGB)"

    # Convert to Optical Density (OD) space
    # The epsilon avoids log(0).
    OD = -np.log10((imgs / 255.0) + 1e-6)

    # Reshape to (N, H*W, 3)
    OD_flat = OD.reshape(N, -1, 3)  # shape: (N, H*W, 3)

    # Compute pseudo-inverse of stain matrix: yields Kx3 where K=number of stains (2 or 3)
    inv_stain = np.linalg.pinv(stain_matrix)

    # Deconvolve: multiply OD by inv_stain.T
    # OD_flat: (N, H*W, 3), inv_stain.T: (3, K) -> C_flat: (N, H*W, K)
    C_flat = OD_flat.dot(inv_stain.T)

    # Extract H (channel 0) and E (channel 1)
    H_flat = C_flat[..., 0]
    E_flat = C_flat[..., 1]

    # Reshape back to (N, H, W)
    H_batch = H_flat.reshape(N, H, W)
    E_batch = E_flat.reshape(N, H, W)

    # Clip negatives to zero
    H_batch = np.clip(H_batch, 0, None)
    E_batch = np.clip(E_batch, 0, None)

    # If input was single image, squeeze the batch dimension
    if single:
        H_batch = H_batch[0]
        E_batch = E_batch[0]

    return H_batch, E_batch

def get_stain_channels(image, stain_matrix):
    """
    Compute both hematoxylin and eosin channels using color deconvolution

    Parameters
    ----------
        image: Input image RGB image in 0-255 uint8.
        stain_matrix: A 3x3 matrix where the first column is hematoxylin and the second is eosin

    Returns
    -------
        H_channel: Hematoxylin channel (nuclear signal)
        E_channel: Eosin channel (cytoplasmic/extracellular signal)
    """
    # convert image to float
    image = image.astype(np.float32)

    # Convert to optical density (OD) space; the epsilon avoids log(0).
    OD = -np.log10((image / 255.0) + 1e-6)

    # get image dimensions
    H_img, W_img, _ = image.shape

    # reshape the OD image to a 2D array with shape (3, H*W)
    OD_reshaped = OD.reshape((-1, 3)).T # shape: (3, number of pixels)

    # compute the inverse of the stain matrix
    inv_stain = np.linalg.pinv(stain_matrix)

    # calculate stain concentrations by multiplying the inverse stain matrix with OD values
    C = np.dot(inv_stain, OD_reshaped) # shape: (3, number of pixels)

    # reshape the first channel to get the hematoxylin channel
    H_channel = C[0, :].reshape((H_img, W_img) )
    # reshape the second channel to get the eosin channel
    E_channel = C[1, :].reshape((H_img, W_img))

    # clip negative values to 0
    H_channel = np.clip(H_channel, 0, None)
    E_channel = np.clip(E_channel, 0, None)

    return H_channel, E_channel


def _init_worker(slide_path: str,
                 nuc_path: Optional[str],
                 min_frac: float,
                 max_frac: float,
                 bgt_thresh_low: int,
                 bgt_thresh_high: int,
                 atf_frac: float):
    global _slide, _nuc_gdf, _nuc_index
    global _min_nuc_frac, _max_nuc_frac
    global _bgt_thresh_low, _bgt_thresh_high, _atf_frac

    _slide = openslide.OpenSlide(slide_path)
    if nuc_path:
        _nuc_gdf = load_gdf(nuc_path)
        try:
            _nuc_index = _nuc_gdf.sindex
        except Exception:
            _nuc_index = None
    else:
        _nuc_gdf, _nuc_index = None, None

    _min_nuc_frac, _max_nuc_frac = min_frac, max_frac
    _bgt_thresh_low, _bgt_thresh_high, _atf_frac = bgt_thresh_low, bgt_thresh_high, atf_frac

def _extract_patch_worker(
    coord: Tuple[int, int, int, int]
) -> Optional[Tuple[Tuple[int, int, int, int], np.ndarray]]:
    """Worker: read a patch, apply artifact- and nuclei-based filters."""
    x0, y0, w0, h0 = coord
    try:
        img = _slide.read_region((x0, y0), 0, (w0, h0)).convert("RGB")
        patch = np.array(img)

        if is_artifact_patch(
            patch,
            brightness_thresh_high=_bgt_thresh_high,
            brightness_thresh_low=_bgt_thresh_low,
            frac_thresh=_atf_frac,
        ):
            return None

        # nuclei filtering
        if _nuc_gdf is not None:
            mask = get_nuclei_mask(
                roi_shape=(h0, w0),
                full_bounds=(x0, y0, x0 + w0, y0 + h0),
                nuc_gdf=_nuc_gdf,
                dilation_pixels=0,
            )
            frac = mask.mean()
            if not (_min_nuc_frac <= frac <= _max_nuc_frac):
                return None

        return coord, patch

    except Exception as e:
        logging.error("Patch extraction failed at %s: %s", coord, e)
        return None

def parallel_extract_patches(
    slide_path: str,
    coords_level0: List[Tuple[int, int, int, int]],
    nuc_path: Optional[str],
    min_frac: float,
    max_frac: float,
    bgt_thresh_low: int = 50,
    bgt_thresh_high: int = 220,
    atf_frac: float = 0.20,
    num_workers: int = 4
) -> Tuple[List[Tuple[int, int, int, int]], List[np.ndarray]]:
    """Parallel patch extraction with built-in filtering.

    Returns
    -------
    accepted_coords, patches
        accepted_coords[i] corresponds to patches[i]
    """
    with multiprocessing.Pool(
        processes=num_workers,
        initializer=_init_worker,
        initargs=(slide_path, nuc_path, min_frac, max_frac, bgt_thresh_low, bgt_thresh_high, atf_frac)
    ) as pool:
        results = pool.map(_extract_patch_worker, coords_level0)

    accepted = [r for r in results if r is not None]
    accepted_coords = [coord for coord, _ in accepted]
    patches = [patch for _, patch in accepted]

    logging.info("Extracted %d/%d patches", len(patches), len(coords_level0))
    return accepted_coords, patches


def _macenko_batch(
    batch: List[np.ndarray],
    alpha: float,
    beta: float,
    max_pixels: int,
    min_valid: int,
    od_sample_size: int,
    rng: np.random.Generator
) -> Tuple[np.ndarray, int, List[np.ndarray]]:
    """
    Compute batch covariance C and collect OD fragments.

    od_sample_size : max number of OD points retained per patch to bound memory.
    """
    Cb = np.zeros((3, 3), dtype=np.float64)
    cnt = 0
    od_list: List[np.ndarray] = []
    for img in batch:
        pix = img.reshape(-1, 3).astype(np.float32)
        if pix.shape[0] > max_pixels:
            pix = pix[rng.choice(pix.shape[0], max_pixels, replace=False)]
        OD = -np.log10((pix / 255.0) + 1e-6)
        ODf = OD[np.all(OD > beta, axis=1)]
        if ODf.shape[0] >= min_valid:
            Cb += ODf.T @ ODf
            cnt += ODf.shape[0]
            # limit OD fragment buffer size
            if ODf.shape[0] > od_sample_size:
                od_list.append(ODf[rng.choice(ODf.shape[0], od_sample_size, replace=False)])
            else:
                od_list.append(ODf)
    return Cb, cnt, od_list

# ---------------------------------------------------------------------
# Vector / matrix helpers
# ---------------------------------------------------------------------
def _normalize_vec(v: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    v = np.asarray(v, dtype=np.float64)
    n = np.linalg.norm(v)
    if n < eps:
        raise ValueError("Cannot normalize near-zero vector.")
    return v / n


def _orient_positive(v: np.ndarray) -> np.ndarray:
    """
    Enforce consistent OD direction.
    """
    v = _normalize_vec(v)
    if v.sum() < 0:
        v = -v
    return v


def _angle_deg(a: np.ndarray, b: np.ndarray) -> float:
    a = _normalize_vec(a)
    b = _normalize_vec(b)
    cs = np.clip(float(np.dot(a, b)), -1.0, 1.0)
    return float(np.degrees(np.arccos(cs)))


def _build_full_matrix(h: np.ndarray, e: np.ndarray) -> np.ndarray:
    """
    Build a full-rank 3x3 stain basis [H E R], where R is the orthogonal residual.
    """
    h = _orient_positive(h)
    e = _orient_positive(e)

    r = np.cross(h, e)
    nr = np.linalg.norm(r)
    if nr < 1e-8:
        raise ValueError("Estimated H and E vectors are nearly collinear.")
    r = r / nr

    return np.column_stack([h, e, r])


# ---------------------------------------------------------------------
# Nucleus mask helper
# ---------------------------------------------------------------------
def _make_local_nuc_mask_from_gdf(
    nuc_gdf: Optional[gpd.GeoDataFrame],
    x: int,
    y: int,
    patch_w: int,
    patch_h: int
) -> np.ndarray:
    """
    Rasterize nuclei fully contained in a patch into a local boolean mask.
    """
    mask = np.zeros((patch_h, patch_w), dtype=bool)

    if nuc_gdf is None or nuc_gdf.empty or "geometry" not in nuc_gdf.columns:
        return mask

    roi_poly = box(x, y, x + patch_w, y + patch_h)

    try:
        sindex = nuc_gdf.sindex
        idxs = list(sindex.intersection(roi_poly.bounds))
        nuclei = nuc_gdf.iloc[idxs]
    except Exception:
        nuclei = nuc_gdf

    nuclei = nuclei[nuclei.intersects(roi_poly)]
    nuclei = nuclei[nuclei.within(roi_poly)]

    if nuclei.empty:
        return mask

    for _, row in nuclei.iterrows():
        geom = translate(row.geometry, xoff=-x, yoff=-y)
        if geom.is_empty:
            continue

        if geom.geom_type == "Polygon":
            polys = [geom]
        elif geom.geom_type == "MultiPolygon":
            polys = list(geom.geoms)
        else:
            continue

        for poly in polys:
            xs, ys = poly.exterior.coords.xy
            rr, cc = sk_polygon(np.asarray(ys), np.asarray(xs), shape=mask.shape)
            mask[rr, cc] = True

            for ring in poly.interiors:
                xh, yh = ring.coords.xy
                rrh, cch = sk_polygon(np.asarray(yh), np.asarray(xh), shape=mask.shape)
                mask[rrh, cch] = False

    return mask


# ---------------------------------------------------------------------
# Deconvolution helper used only for H/E ordering
# ---------------------------------------------------------------------
def _deconvolve_two_channel(
    img: np.ndarray,
    stain_matrix_3x2: np.ndarray
) -> np.ndarray:
    """
    Return 2 x N concentration matrix for a 3x2 stain basis.
    """
    img = np.asarray(img, dtype=np.float32)
    od = -np.log10((img / 255.0) + 1e-6)
    x = od.reshape(-1, 3).T
    c = np.linalg.pinv(stain_matrix_3x2) @ x
    return c

# --------------------------------------
# H/E assignment by nuclei enrichment
# --------------------------------------
def _assign_he_by_nuclei(
    v1: np.ndarray,
    v2: np.ndarray,
    sample_patches: Optional[List[np.ndarray]] = None,
    sample_nuc_masks: Optional[List[np.ndarray]] = None
):
    """
    Assign two candidate stain vectors to (H, E) using nuclei enrichment only.

    Returns
    -------
    (h, e), info_dict

    Notes
    -----
    - We assume the assignment where channel 1 is more enriched in nuclei
      corresponds to H.
    - If too few informative nucleus-bearing patches are available, we fall back
      to (v1, v2) and flag the assignment as low-confidence.
    """
    v1 = _orient_positive(v1)
    v2 = _orient_positive(v2)

    info = {
        "assignment_method": None,
        "nuc_score_12": np.nan,
        "nuc_score_21": np.nan,
        "nuc_used": 0,
        "low_confidence_assignment": False,
    }

    if sample_patches is None or sample_nuc_masks is None or len(sample_patches) == 0:
        info["assignment_method"] = "fallback_no_samples"
        info["low_confidence_assignment"] = True
        return (v1, v2), info

    m12 = np.column_stack([v1, v2])  # H=v1, E=v2
    m21 = np.column_stack([v2, v1])  # H=v2, E=v1

    nuc_score_12 = 0.0
    nuc_score_21 = 0.0
    used = 0

    for img, nuc_mask in zip(sample_patches, sample_nuc_masks):
        img = np.asarray(img, dtype=np.float32)
        nuc_mask = np.asarray(nuc_mask, dtype=bool)

        if img.ndim != 3 or img.shape[2] != 3:
            continue
        if nuc_mask.shape != img.shape[:2]:
            continue
        if nuc_mask.sum() < 50:
            continue

        c12 = _deconvolve_two_channel(img, m12)
        c21 = _deconvolve_two_channel(img, m21)

        h12 = np.clip(c12[0, :], 0, None).reshape(img.shape[:2])
        h21 = np.clip(c21[0, :], 0, None).reshape(img.shape[:2])

        nuc_score_12 += float(np.median(h12[nuc_mask]))
        nuc_score_21 += float(np.median(h21[nuc_mask]))
        used += 1

    info["nuc_score_12"] = float(nuc_score_12) if used > 0 else np.nan
    info["nuc_score_21"] = float(nuc_score_21) if used > 0 else np.nan
    info["nuc_used"] = int(used)

    if used == 0:
        info["assignment_method"] = "fallback_no_informative_nuclei"
        info["low_confidence_assignment"] = True
        return (v1, v2), info

    if nuc_score_12 >= nuc_score_21:
        info["assignment_method"] = "nuclei"
        return (v1, v2), info
    else:
        info["assignment_method"] = "nuclei"
        return (v2, v1), info


# ---------------------------------------------------------------------
# Main robust stain-matrix estimation
# ---------------------------------------------------------------------
def build_slide_matrices(
    slide_path: str,
    out_path: str,
    area_path: Optional[str] = None,
    nuc_path: Optional[str] = None,
    unwanted_classes: List[str] = ["areahemorragia", "serum", "areaomentum"],
    thumbnail_size: Tuple[int, int] = (1024, 1024),
    tissue_mask_method: str = "otsu",
    morph_kernel_size: int = 3,
    tissue_threshold: float = 0.8,
    thumb_patch_size: int = 4,
    patches_per_slide: int = 100,
    candidate_factor: int = 2,
    min_nuc_frac: float = 0.01,
    max_nuc_frac: float = 1.0,
    num_workers: int = 4,
    bgt_thresh_low: int = 50,
    bgt_thresh_high: int = 220,
    atf_frac: float = 0.20,
    alpha: float = 0.1,
    beta: float = 0.15,
    max_pixels: int = 100000,
    min_valid: int = 1000,
    batch_size: int = 100,
    od_sample_size: int = 5000,
    seed: int = 42,
    ordering_patch_size: int = 512,
    ordering_max_patches: int = 12
) -> bool:
    """
    Slide-level stain matrix estimation using:
      - slide-specific Macenko
      - positive vector orientation
      - nuclei-based H/E ordering
      - internal QC

    Returns
    -------
    bool
        True if matrix written, False if early exit.
    """
    logging.info("Processing slide: %s", slide_path)
    rng = np.random.default_rng(seed)

    area_unwanted = None
    if area_path and os.path.exists(area_path):
        area_unwanted = load_gdf(area_path)
        if "class_name" in area_unwanted.columns:
            area_unwanted = area_unwanted[area_unwanted["class_name"].isin(unwanted_classes)]
        else:
            logging.warning("No 'class_name' column in unwanted-region GDF; skipping unwanted filter.")

    nuc_gdf = None
    if nuc_path and os.path.exists(nuc_path):
        try:
            nuc_gdf = gpd.read_feather(nuc_path)
            nuc_gdf = nuc_gdf.reset_index(drop=True)
        except Exception as e:
            logging.warning("Failed to load nucleus GDF %s: %s", nuc_path, e)
            nuc_gdf = None

    slide = openslide.OpenSlide(slide_path)
    orig_w, orig_h = slide.dimensions

    tw, th = thumbnail_size
    aspect = orig_w / orig_h
    if aspect > 1:
        th = int(tw / aspect)
    else:
        tw = int(th * aspect)

    thumb_np = np.array(slide.get_thumbnail((tw, th)))
    slide.close()

    tissue_mask = get_tissue_mask(
        thumb_np,
        method=tissue_mask_method,
        morph_kernel_size=morph_kernel_size
    )

    coords_thumb = sample_tissue_coords(
        tissue_mask,
        thumb_patch_size,
        tissue_threshold,
        patches_per_slide,
        candidate_factor,
        rng
    )
    if coords_thumb.size == 0:
        logging.warning("No tissue patches found for slide %s", slide_path)
        return False

    coords0 = filter_coords_region(
        (orig_w, orig_h),
        coords_thumb,
        (tw, th),
        thumb_patch_size,
        area_unwanted
    )
    coords0 = coords0[:patches_per_slide * candidate_factor]

    if not coords0:
        logging.warning("All candidate patches filtered out by unwanted regions for %s", slide_path)
        return False

    accepted_coords, patches = parallel_extract_patches(
        slide_path,
        coords0,
        nuc_path,
        min_nuc_frac,
        max_nuc_frac,
        bgt_thresh_low,
        bgt_thresh_high,
        atf_frac,
        num_workers
    )

    if len(patches) < 5:
        logging.warning("Not enough valid patches (%d) for %s", len(patches), slide_path)
        return False

    totalC = np.zeros((3, 3), dtype=np.float64)
    total_cnt = 0
    od_fragments: List[np.ndarray] = []

    for i in range(0, len(patches), batch_size):
        batch = patches[i:i + batch_size]
        Cb, cnt, od_list = _macenko_batch(
            batch=batch,
            alpha=alpha,
            beta=beta,
            max_pixels=max_pixels,
            min_valid=min_valid,
            od_sample_size=od_sample_size,
            rng=rng
        )
        totalC += Cb
        total_cnt += cnt
        od_fragments.extend(od_list)

    if total_cnt == 0 or len(od_fragments) == 0:
        raise RuntimeError(f"No valid OD pixels for stain estimation: {slide_path}")

    eigvals, eigvecs = np.linalg.eigh(totalC)
    top2 = eigvecs[:, -2:].T  # shape (2, 3)

    all_angles = np.concatenate([
        np.arctan2((od @ top2.T)[:, 1], (od @ top2.T)[:, 0])
        for od in od_fragments
    ])

    lo, hi = np.percentile(all_angles, [alpha * 100, 100 - alpha * 100])

    v1 = top2.T @ np.array([math.cos(lo), math.sin(lo)], dtype=np.float64)
    v2 = top2.T @ np.array([math.cos(hi), math.sin(hi)], dtype=np.float64)

    v1 = _orient_positive(v1)
    v2 = _orient_positive(v2)

    # -------------------------------------------------------------
    # Build samples for nuclei-based ordering
    # -------------------------------------------------------------
    sample_patches: List[np.ndarray] = []
    sample_nuc_masks: List[np.ndarray] = []

    try:
        n_assign = min(len(accepted_coords), len(patches), ordering_max_patches)

        for coord, patch_full in zip(accepted_coords[:n_assign], patches[:n_assign]):
            x, y, w0, h0 = coord

            # reuse the already accepted patch; crop only if larger than ordering_patch_size
            ph = min(int(h0), int(patch_full.shape[0]), ordering_patch_size)
            pw = min(int(w0), int(patch_full.shape[1]), ordering_patch_size)

            patch = patch_full[:ph, :pw].copy()
            sample_patches.append(patch)

            if nuc_gdf is not None and "geometry" in nuc_gdf.columns:
                nuc_mask = _make_local_nuc_mask_from_gdf(
                    nuc_gdf=nuc_gdf,
                    x=int(x),
                    y=int(y),
                    patch_w=pw,
                    patch_h=ph
                )
            else:
                nuc_mask = np.zeros((ph, pw), dtype=bool)

            sample_nuc_masks.append(nuc_mask)

    except Exception as e_assign:
        logging.warning("Failed to build nuclei-ordering samples for %s: %s", slide_path, e_assign)
        sample_patches = []
        sample_nuc_masks = []

    (h, e), assign_info = _assign_he_by_nuclei(
        v1=v1,
        v2=v2,
        sample_patches=sample_patches,
        sample_nuc_masks=sample_nuc_masks
    )

    mat = _build_full_matrix(h, e)

    # --------------
    # Internal QC
    # --------------
    qc = {
        "slide_name": os.path.basename(slide_path),
        "assignment_method": assign_info.get("assignment_method"),
        "nuc_score_12": assign_info.get("nuc_score_12", np.nan),
        "nuc_score_21": assign_info.get("nuc_score_21", np.nan),
        "nuc_used": assign_info.get("nuc_used", 0),
        "low_confidence_assignment": assign_info.get("low_confidence_assignment", False),
        "angle_he_deg": _angle_deg(h, e),
        "cond_number": float(np.linalg.cond(mat))
    }

    vec = mat.flatten(order="F")
    cols = (
        [f"H{i+1}" for i in range(3)] +
        [f"E{i+1}" for i in range(3)] +
        [f"R{i+1}" for i in range(3)]
    )

    df = pd.DataFrame([vec], columns=cols)

    for k, v in qc.items():
        if k != "slide_name":
            df[k] = v

    out_dir = os.path.dirname(out_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    df.insert(0, "slide_name", os.path.basename(slide_path))
    df.to_csv(out_path, index=False)
    logging.info("Saved stain matrix to %s", out_path)
    return True
