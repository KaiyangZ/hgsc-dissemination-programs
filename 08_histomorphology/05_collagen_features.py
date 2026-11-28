#!/usr/bin/env python
# coding: utf-8

import sys
import cv2
import numpy as np
import openslide
import atexit
import multiprocessing
import pandas as pd
import geopandas as gpd
import functools
from pathlib import Path
from shapely.geometry import box

from affine import Affine
from rasterio.features import rasterize

from skimage.color import rgb2gray
from skimage.feature import canny
from skimage.morphology import binary_dilation, binary_erosion, remove_small_objects
from skimage.measure import label as sklabel, regionprops, regionprops_table
from functools import lru_cache


# Workflow:
# 1. extract tissue mask from thumbnail;
# 2. map the thumbnail tissue mask to original coordinates;
# 3. get padded patches from the original coordinates and filter patches so that only patches intersects with stroma areas are kept;
# 4. for each filtered patch, mask out nuclei and convert masked image to grayscale;
# 5. apply canny edge detection;
# 6. perform connected component analysis to isolate individual edges;


# Output per ROI: roi_coords, stroma_ratio, cancer_ratio, cfod_entropy,
# CollagenFiberEdges.Counts.NormNoOfEdges,
# CollagenFiberEdges.Counts.Straight2AllEdges,
# CollagenFiberEdges.Morphology.MajorAxisLength.Mean.


# global variable for worker processes
worker_slide = None
worker_area_gdf = None
worker_nuc_gdf = None
area_sindex = None
nuc_sindex = None

@lru_cache(maxsize=256)
def read_region_cached(x_start, y_start, width, height, level):
    global worker_slide
    region = worker_slide.read_region((x_start, y_start), level, (width, height)).convert("RGB")
    return np.array(region)

# worker initializer: open the slide and load area and nuclei gdf once per process
def init_worker(slide_path, area_gdf, nuc_gdf):
    """
    Initialize the worker by opening the slide and storing a copy of the area_gdf.
    Registers a cleanup function to close the slide when the worker exits.

    Parameters:
    -----------
      slide_path (str): path to the whole-slide image
      area_gdf (GeoDataFrame): pre-segmented areas with a 'class_name' column
    """
    global worker_slide, worker_area_gdf, worker_nuc_gdf, area_sindex, nuc_sindex
    worker_slide = openslide.OpenSlide(slide_path)
    worker_area_gdf = area_gdf.copy()
    worker_nuc_gdf = nuc_gdf.copy()
    # build spatial indices
    area_sindex = worker_area_gdf.sindex
    nuc_sindex = worker_nuc_gdf.sindex
    atexit.register(lambda: worker_slide.close() )


# get tissue mask
def get_tissue_mask(rgb_image, method = "otsu", thresh=220, morph_kernel_size = 0):
    """
    Create a tissue mask using methods like Otsu's thresholding or adaptive thresholding.

    """
    # convert the RGB image to grayscale
    gray = cv2.cvtColor(rgb_image, cv2.COLOR_RGB2GRAY)

    if method == "otsu":
        # use otsu's thresholding to separate tissue from background
        _, tissue_mask = cv2.threshold(gray, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    elif method == "adaptive":
        # use adaptive thresholding to handle varying illumination
        tissue_mask = cv2.adaptiveThreshold(gray, 255, cv2.ADAPTIVE_THRESH_GAUSSIAN_C, cv2.THRESH_BINARY_INV, 11, 2)
    else:
        # use simple thresholding as a fallback
        tissue_mask = (gray < thresh).astype(np.uint8) * 255

    if morph_kernel_size > 0:
        kernel = np.ones((morph_kernel_size, morph_kernel_size), np.uint8)
        tissue_mask = cv2.morphologyEx(tissue_mask, cv2.MORPH_CLOSE, kernel)

    return tissue_mask > 0


def remove_edge_artifacts(tissue_mask,
                          aspect_ratio_threshold_low=0.2,
                          aspect_ratio_threshold_high=5,
                          erosion_kernel = None,
                          connectivity = 8
                          ):
    """
    Remove artifacts (such as glass edges) that appear along the border of the tissue mask.
    """
    # convert tissue_mask to uint8 if it is a boolean array
    if tissue_mask.dtype != np.uint8:
        tissue_mask = (tissue_mask.astype(np.uint8)) * 255

    # use a default 3x3 kernel if none provided
    if erosion_kernel is None:
        erosion_kernel = np.ones((3, 3), np.uint8)

    # compute the tisse mask border
    eroded = cv2.erode(tissue_mask, erosion_kernel, iterations = 1)
    # the border is the difference between the original mask and the eroded mask
    mask_border = cv2.subtract(tissue_mask, eroded)

    # perform connected components analysis on the tissue mask
    num_labels, labels, stats, _ = cv2.connectedComponentsWithStats(tissue_mask, connectivity = connectivity)
    clean_mask = np.zeros_like(tissue_mask)

    for i in range(1, num_labels):
        x, y, w, h, area = stats[i]
        component_mask = (labels == i).astype(np.uint8) * 255

        # check if the component touches the tissue mask border
        touches_tissue_border = np.any(cv2.bitwise_and(component_mask, mask_border) > 0)

        # compute the aspect ratio
        aspect_ratio = w / h if h > 0 else 0
        is_line_like = (aspect_ratio > aspect_ratio_threshold_high or aspect_ratio < aspect_ratio_threshold_low)

        # remove the component if it touches the border and is line-like
        if touches_tissue_border and is_line_like:
            continue

        clean_mask[labels == i] = 255

    return clean_mask


def get_area_mask(roi_polygon, roi_shape, stroma_class='areastroma', cancer_class='area_cin', area_gdf=None):
    """
    Rasterize the geometries from area_gdf that intersect the ROI polygon
    to create stroma and cancer masks.

    """
    global worker_area_gdf, area_sindex
    if area_gdf is None:
        global worker_area_gdf
        area_gdf = worker_area_gdf
    if area_gdf is None:
        raise ValueError("No area GeoDataFrame provided or loaded.")

    # use spatial index to get candidate geometries quickly
    candidate_idx = list(area_sindex.intersection(roi_polygon.bounds))
    candidate_areas = area_gdf.iloc[candidate_idx]

    stroma_areas = candidate_areas[candidate_areas['class_name'].str.lower() == stroma_class.lower()]
    cancer_areas = candidate_areas[candidate_areas['class_name'].str.lower() == cancer_class.lower()]

    stroma_intersect = stroma_areas[stroma_areas.intersects(roi_polygon) ]
    cancer_intersect = cancer_areas[cancer_areas.intersects(roi_polygon) ]

    minx, miny, maxx, maxy = roi_polygon.bounds

    # create a transform with the bottom-left corner as the origin
    transform = Affine.translation(minx, miny) * Affine.scale(1, 1) # 1:1 pixel mapping

    stromal_mask = rasterize(
        [(geom, 1) for geom in stroma_intersect.geometry],
        out_shape=roi_shape,
        transform=transform,
        fill=0,
        all_touched=True,
        dtype=np.uint8
    ).astype(bool)

    cancer_mask = rasterize(
        [(geom, 1) for geom in cancer_intersect.geometry],
        out_shape=roi_shape,
        transform=transform,
        fill=0,
        all_touched=True,
        dtype=np.uint8
    ).astype(bool)

    return stromal_mask, cancer_mask


def get_nuclei_mask(roi_shape, full_bounds, nuc_gdf, dilation_pixels=0):
    """
    Create a boolean mask for nuclei, without overwriting the ROI pixel values.

    """
    global nuc_sindex
    x_start, y_start, x_end, y_end = full_bounds
    roi_h, roi_w = roi_shape
    # get nuclei that intersect this patch.
    roi_box = box(x_start, y_start, x_end, y_end)
    candidate_idx = list(nuc_sindex.intersection(roi_box.bounds))
    candidate_nuclei = nuc_gdf.iloc[candidate_idx]
    nuc_in_roi = candidate_nuclei[candidate_nuclei.intersects(roi_box)]
    if nuc_in_roi.empty:
        return np.zeros(roi_shape, dtype=bool)

    # prepare shapes for rasterization: each geometry paired with a value (255).
    shapes = ((geom, 1) for geom in nuc_in_roi.geometry if not geom.is_empty)
    # create an affine transform that maps patch pixels to slide coordinates.
    transform = (Affine.translation(x_start, y_start) *
                 Affine.scale((x_end - x_start) / roi_w,
                            (y_end - y_start) / roi_h) )
    # rasterize the nuclei geometries to produce a binary mask.
    mask = rasterize(shapes=shapes, out_shape=(roi_h, roi_w), transform=transform,
                     fill=0, all_touched=True, dtype=np.uint8)
    # dilate the mask to expand nucleus boundaries
    kernel = np.ones((dilation_pixels, dilation_pixels), np.uint8)
    dilated = cv2.dilate(mask, kernel, iterations = 1)

    # set all masked pixels to mask_value.
    nuclei_mask = (dilated == 1)
    return nuclei_mask


def get_white_hole_mask(roi, brightness_thresh=220, min_size=2048, dilation_pixels=0):
    """Detect white holes using intensity thresholding"""
    gray = cv2.cvtColor(roi, cv2.COLOR_RGB2GRAY)
    white_regions = (gray > brightness_thresh).astype(np.uint8)

    white_regions = cv2.morphologyEx(white_regions, cv2.MORPH_CLOSE, np.ones((3,3), np.uint8))
    white_regions = remove_small_objects(white_regions.astype(bool), min_size=min_size)

    white_regions = binary_dilation(white_regions, footprint=np.ones((dilation_pixels, dilation_pixels)))

    return white_regions


def isolate_collagen_fibers(roi, stromal_mask, nuclei_mask,
                            white_hole_mask, sigma = 1.5,
                           min_size = 16, morph_kernel_size = 5):
    """
    Isolate collagen fibers within a ROI.

    """
    # Normalize the image and convert to grayscale
    roi_float = roi.astype(np.float32) / 255.0
    grayscale = rgb2gray(roi_float)

    collagen_grayscale = 1 - grayscale

    # exclude non-stromal, nuclei or hemorrhage pixels
    valid_mask = stromal_mask & (~nuclei_mask) & (~white_hole_mask)

    collagen_grayscale[~valid_mask] = 0

    collagen_grayscale_canny = np.where(valid_mask, collagen_grayscale, 0)

    # Detect edges using Canny edge detector
    collagen_edges = canny(collagen_grayscale_canny, sigma=sigma)

    other_edges = binary_dilation(~valid_mask, footprint=np.ones((morph_kernel_size, morph_kernel_size)))
    eroded = binary_erosion(~valid_mask, footprint=np.ones((morph_kernel_size, morph_kernel_size)))
    other_edges[eroded] = False
    collagen_edges[other_edges] = False
    # Label connected components and remove small objects.
    labeled_edges = sklabel(collagen_edges, connectivity=2)
    if np.max(labeled_edges) == 1:
        # only one object was found, convert to boolean and remove small objects
        cleaned_binary = remove_small_objects(collagen_edges, min_size=min_size)
        # convert the cleaned binary mask back to a labeled image
        collagen_edges_clean = sklabel(cleaned_binary, connectivity=2)
    else:
        collagen_edges_clean = remove_small_objects(labeled_edges, min_size=min_size, connectivity=2)
    return collagen_edges_clean, collagen_grayscale


def compute_entropy_metrics(labeled_edges, n_bins=18, straight_thresh=0.2):
    props = regionprops(labeled_edges)
    if not props:
        return {'cfod_entropy': np.nan}

    # CFOD-TS style: consider only straight fibers
    rp = regionprops_table(labeled_edges,
                           properties=['orientation', 'major_axis_length', 'minor_axis_length'])
    eprops = pd.DataFrame(rp)
    if eprops.empty:
        return {'cfod_entropy': np.nan}

    eprops['minor_major_ratio'] = eprops['minor_axis_length'] / np.maximum(1e-8, eprops['major_axis_length'])
    eprops['isStraight'] = eprops['minor_major_ratio'] < straight_thresh
    straight = eprops[eprops['isStraight']].copy()
    if straight.empty:
        cfod_entropy = np.nan
    else:
        straight['absAngle'] = straight['orientation'].abs()
        # histogram entropy of orientations (unweighted)
        hist_orient, _ = np.histogram(straight['absAngle'].values,
                                      bins=n_bins, range=(0, np.pi/2))
        # build length-weighted co-occurrence matrix
        bins = np.arange(0, np.pi/2, np.pi/(2*n_bins))
        straight['angleBin'] = np.digitize(straight['absAngle'], bins = bins) - 1
        cooc = np.zeros((n_bins, n_bins), dtype=np.float32 )
        for _, row in straight.iterrows():
            weighted_hist = np.float32(hist_orient.copy())
            weighted_hist[row['angleBin']] -= 1 # exclude fiber iterself
            weighted_hist *= row['major_axis_length']
            cooc[row['angleBin']] += weighted_hist
        if cooc.sum() > 0:
            cooc /= cooc.sum()
            cfod_entropy = -np.dot(cooc.ravel(), np.log2(cooc.ravel() + 1e-6))
        else:
            cfod_entropy = np.nan
    return {'cfod_entropy': cfod_entropy}


def process_roi_worker(roi_coords, padding=50, level=0, stroma_class='areastroma', cancer_class='area_cin',
                       hole_brightness_thresh=220, hole_min_size=2048, hole_dilation=0,
                      sigma = 1.5, min_size = 16, morph_kernel_size = 5, nuclei_dilation = 0,
                       n_bins=18, straight_thresh = 0.2
                      ):
    """
    Process one ROI using the global worker_slide and worker_area_gdf.

    Returns:
      dict or None: e.g.,
        {
            'roi_coords': roi_coords,
            'cfod_entropy': ...,
            'stroma_ratio': ...,
            'cancer_ratio': ...,
            'CollagenFiberEdges.Counts.NormNoOfEdges': ...,
            'CollagenFiberEdges.Counts.Straight2AllEdges': ...,
            'CollagenFiberEdges.Morphology.MajorAxisLength.Mean': ...
        }
    """
    global worker_slide, worker_area_gdf, worker_nuc_gdf
    try:
        x, y, w, h = roi_coords
        roi_poly = box(x, y, x+w, y+h)
        roi_shape = (h, w)
        # get area-based masks and compute area ratios
        stroma_mask_area, cancer_mask_area = get_area_mask(roi_poly, roi_shape, stroma_class, cancer_class)
        stroma_ratio_area = np.sum(stroma_mask_area)/(w * h)
        cancer_ratio_area = np.sum(cancer_mask_area)/(w * h)
        if stroma_ratio_area == 0:
            return None

        # load ROI with padding
        x_start = max(x - padding, 0)
        y_start = max(y - padding, 0)
        x_end = x + w + padding
        y_end = y + h + padding

        region_width = x_end - x_start
        region_height = y_end - y_start

        roi = read_region_cached(x_start, y_start, region_width, region_height, level)
        roi = np.array(roi)

        # build a separate nuclei_mask (NOT overwriting the ROI)
        roi_bounds = (x_start, y_start, x_end, y_end)
        nuclei_mask_full = get_nuclei_mask(roi.shape[:2], roi_bounds, worker_nuc_gdf, dilation_pixels=nuclei_dilation)

        # get white hole mask
        white_hole_mask_full = get_white_hole_mask(roi, brightness_thresh=hole_brightness_thresh, min_size=hole_min_size, dilation_pixels=hole_dilation)

        # crop to central ROI (removing padding)
        if roi.shape[0] > 2 * padding and roi.shape[1] > 2 * padding:
            central_roi = roi[padding:-padding, padding:-padding]
            central_nuclei_mask = nuclei_mask_full[padding:-padding, padding:-padding]
            central_hole_mask = white_hole_mask_full[padding:-padding, padding:-padding]
        else:
            central_roi = roi
            central_nuclei_mask = nuclei_mask_full
            central_hole_mask = white_hole_mask_full

        central_roi_shape = (central_roi.shape[0], central_roi.shape[1])

        # generate area-based masks for the central ROI
        central_stroma_mask, _ = get_area_mask(roi_poly, central_roi_shape, stroma_class, cancer_class)

        central_valid_mask = central_stroma_mask & (~central_nuclei_mask) & (~central_hole_mask)

        # collagen detection: isolate collagen fibers from the nuclei-masked ROI
        collagen_edges, _ = isolate_collagen_fibers(central_roi,
                                                    stromal_mask = central_stroma_mask,
                                                    nuclei_mask= central_nuclei_mask,
                                                    white_hole_mask=central_hole_mask,
                                                    sigma=sigma,
                                                    min_size=min_size,
                                                    morph_kernel_size=morph_kernel_size
                                                   )

        # compute CFOD entropy
        entropy_metrics = compute_entropy_metrics(collagen_edges,
                                                  n_bins=n_bins,
                                                  straight_thresh=straight_thresh)

        # compute the requested collagen features using regionprops
        try:
            if np.max(collagen_edges) > 0:
                # extract region properties for each collagen fiber
                props_dict = regionprops_table(
                    collagen_edges,
                    properties=('major_axis_length', 'minor_axis_length')
                )
                eprops = pd.DataFrame(props_dict)
                # compute minor/major axis ratio for each fiber
                eprops['minorMajorAxisRatio'] = (
                    eprops['minor_axis_length']/ (eprops['major_axis_length'] + 1e-8)
                )
                eprops['isStraight'] = (eprops['minorMajorAxisRatio'] < straight_thresh)

                # normalize counts by the total valid area in the central ROI
                total = np.sum(central_valid_mask)
                norm_no_edges = eprops.shape[0] / total if total > 0 else np.nan
                norm_no_straight_edges = eprops['isStraight'].sum() / total if total > 0 else np.nan
                straight_to_all = norm_no_straight_edges/norm_no_edges if norm_no_edges > 0 else np.nan

                # mean fiber major axis length
                major_axis_mean = eprops['major_axis_length'].mean() if not eprops.empty else np.nan
            else:
                norm_no_edges = straight_to_all = major_axis_mean = np.nan
        except Exception as e:
            print (f"Error computing collagen features: {e}")
            norm_no_edges = straight_to_all = major_axis_mean = np.nan

        return {
            'roi_coords': roi_coords,
            'cfod_entropy': entropy_metrics['cfod_entropy'],
            'stroma_ratio': stroma_ratio_area,
            'cancer_ratio': cancer_ratio_area,
            'CollagenFiberEdges.Counts.NormNoOfEdges': norm_no_edges,
            'CollagenFiberEdges.Counts.Straight2AllEdges': straight_to_all,
            'CollagenFiberEdges.Morphology.MajorAxisLength.Mean': major_axis_mean
        }
    except Exception as e:
        print (f"Error processing ROI {roi_coords}: {e}")
        return None

def convert_roi_size_level0_to_thumbnail(roi_width_level0, slide, thumbnail):
    """
    Convert a desired ROI width (assumed square) from level-0 to thumbnail coordinates.

    """
    slide_w, slide_h = slide.dimensions  # (width, height) at level-0
    thumb_h, thumb_w = thumbnail.shape[:2]
    scale_x = thumb_w / slide_w
    return int(round(roi_width_level0 * scale_x))


def convert_roi_thumbnail_to_level0(roi, slide, thumbnail):
    """
    Convert ROI coordinates from thumbnail to level-0 coordinates.

    """
    slide_w, slide_h = slide.dimensions
    thumb_h, thumb_w = thumbnail.shape[:2]
    scale_x = slide_w / thumb_w
    scale_y = slide_h / thumb_h
    x, y, w, h = roi
    return (int(x * scale_x), int(y * scale_y), int(w * scale_x), int(h * scale_y))


def get_bbox(tissue_mask):
    """
    Compute the overall bounding box that covers all tissue in a binary tissue mask.

    """
    coords = np.argwhere(tissue_mask)  # (row, col) where tissue exists
    if coords.size == 0:
        return None
    top, left = coords.min(axis=0)
    bottom, right = coords.max(axis=0)
    return {"x_min": int(left), "y_min": int(top), "x_max": int(right), "y_max": int(bottom)}


def sliding_window_rois(bbox, roi_width, step_frac):
    """
    Generate a grid of sliding-window ROIs for a given bounding box.

    """
    x_min = bbox['x_min']
    y_min = bbox['y_min']
    x_max = bbox['x_max']
    y_max = bbox['y_max']
    rois = []
    step = max(int(roi_width * step_frac), 1)
    for y in range(y_min, y_max - roi_width + 1, step):
        for x in range(x_min, x_max - roi_width + 1, step):
            rois.append((x, y, roi_width, roi_width))
    return rois


def filter_rois_by_tissue_content(rois, tissue_mask, min_tissue_fraction=0):
    """
    Filter ROIs based on the tissue fraction inside each window.

    """
    filtered_rois = []
    for roi in rois:
        x, y, w, h = roi
        # Ensure ROI is within the bounds
        if y + h > tissue_mask.shape[0] or x + w > tissue_mask.shape[1]:
            continue
        roi_mask = tissue_mask[y:y+h, x:x+w]
        tissue_fraction = np.mean(roi_mask > 0)
        if tissue_fraction >= min_tissue_fraction:
            filtered_rois.append(roi)
    return filtered_rois


def generate_and_filter_rois(tissue_mask_thumb, slide, thumbnail, roi_widths_level0, step_frac=0.5, min_tissue_fraction=0):
    """
    Generate sliding-window ROIs from the overall tissue mask bounding box (in thumbnail coordinates)
    for multiple desired ROI sizes (specified at level-0). The candidate ROIs (generated in thumbnail space)
    are filtered by tissue content and then mapped back to level-0 coordinates.

    """
    # compute overall bounding box in thumbnail coordinates.
    bbox_thumb = get_bbox(tissue_mask_thumb)
    if bbox_thumb is None:
        raise ValueError("No tissue found in the tissue mask.")

    # for each desired ROI width at level-0, convert to thumbnail size and generate candidate ROIs.
    candidate_rois = []
    for width in roi_widths_level0:
        roi_width_thumb = convert_roi_size_level0_to_thumbnail(width, slide, thumbnail)
        candidate_rois.extend(sliding_window_rois(bbox_thumb, roi_width_thumb, step_frac))

    # filter candidate ROIs based on the tissue fraction in the thumbnail tissue mask.
    rois_thumb_filtered = filter_rois_by_tissue_content(candidate_rois, tissue_mask_thumb, min_tissue_fraction)

    # convert the filtered ROIs from thumbnail coordinates back to level-0 coordinates.
    rois_level0 = [convert_roi_thumbnail_to_level0(roi, slide, thumbnail) for roi in rois_thumb_filtered]

    return rois_thumb_filtered, rois_level0

def main():
    if len(sys.argv) < 5:
        raise SystemExit("Usage: python 05_collagen_features.py <slide_name> <slide_path> <nuclei.feather> <areas.feather> [out_dir]")
    # Inputs
    out_dir = Path(sys.argv[5]) if len(sys.argv) > 5 else Path("results/08_histomorphology/raw/collagen")
    out_dir.mkdir(parents=True, exist_ok=True)

    slide_name = str(sys.argv[1])

    slide_path = str(sys.argv[2])

    slide = openslide.OpenSlide(slide_path)

    # nuclei and area gdfs
    nuc_gdf_path = str(sys.argv[3])

    area_gdf_path = str(sys.argv[4])

    nuc_gdf = gpd.read_feather(nuc_gdf_path)
    nuc_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)

    area_gdf = gpd.read_feather(area_gdf_path)
    area_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)


    thumbnail_size = (1024, 1024)
    thumb_w, thumb_h = thumbnail_size
    aspect_ratio = slide.dimensions[0]/slide.dimensions[1]

    if aspect_ratio > 1:
        thumb_h = int(thumb_w/aspect_ratio)
    else:
        thumb_w = int(thumb_h * aspect_ratio)

    thumbnail = slide.get_thumbnail((thumb_w, thumb_h))
    thumbnail = np.array(thumbnail)

    # create the tissue mask from the thumbnail
    tissue_mask_thumb = get_tissue_mask(thumbnail, method = "otsu", morph_kernel_size = 0)

    tissue_mask_thumb = remove_edge_artifacts(tissue_mask_thumb, connectivity=8)

    # parameters
    pixel_to_um = float( slide.properties.get('openslide.mpp-x'))
    grid_widths_um = [256]
    grid_widths_px = np.array(grid_widths_um)/pixel_to_um
    step_frac = 1
    min_tissue_fraction = 0.01

    batch_size= 80
    num_workers = 5

    _, rois_level0 = generate_and_filter_rois(tissue_mask_thumb, slide, thumbnail,
                                              grid_widths_px, step_frac,
                                              min_tissue_fraction)


    # for each ROI width, split into batches
    batches = [rois_level0[i:i+batch_size] for i in range(0, len(rois_level0), batch_size)]

    print(f"Generated {len(rois_level0)} ROIs in total, split into {len(batches)} batches.")

    # use a multiprocessing pool with initializer to process batches
    pool_args = (slide_path, area_gdf, nuc_gdf)
    roi_results = []
    partial_worker = functools.partial(process_roi_worker, padding=50,
                                       level=0,
                                       stroma_class='areastroma',
                                       cancer_class='area_cin',
                                       sigma=1.5,
                                       min_size=16,
                                       morph_kernel_size=5,
                                       nuclei_dilation= 8,
                                       hole_min_size=2048,
                                       hole_dilation= 8
                                      )
    with multiprocessing.Pool(processes=num_workers, initializer=init_worker, initargs=pool_args) as pool:
        # Flatten the batch list into a simple list of ROI coordinates
        all_rois = [roi for batch in batches for roi in batch]
        for res in pool.imap_unordered(partial_worker, all_rois, chunksize=10):
            if res is not None:
                roi_results.append(res)
    print(f"Processed {len(roi_results)} ROIs that passed filtering.")


    # reorganize the results
    summary_list = []

    for res in roi_results:
        summary_list.append({
            'roi_coords': res['roi_coords'],
            'stroma_ratio': res['stroma_ratio'],
            'cancer_ratio': res['cancer_ratio'],
            'cfod_entropy': res['cfod_entropy'],
            'CollagenFiberEdges.Counts.NormNoOfEdges': res['CollagenFiberEdges.Counts.NormNoOfEdges'],
            'CollagenFiberEdges.Counts.Straight2AllEdges': res['CollagenFiberEdges.Counts.Straight2AllEdges'],
            'CollagenFiberEdges.Morphology.MajorAxisLength.Mean': res['CollagenFiberEdges.Morphology.MajorAxisLength.Mean']
        })

    summary_df = pd.DataFrame(summary_list)


    summary_df = summary_df.sort_values(by='stroma_ratio', ascending=False)


    summary_df.to_csv(out_dir / f"{slide_name}.csv", index = False)


if __name__ == "__main__":
    main()
