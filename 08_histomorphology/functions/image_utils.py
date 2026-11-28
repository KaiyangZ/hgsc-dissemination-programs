#!/usr/bin/env python
# coding: utf-8

import cv2
import numpy as np
import geopandas as gpd
from shapely.geometry import box
from shapely.prepared import prep

from affine import Affine
from rasterio.features import rasterize

from skimage.measure import label as sklabel, regionprops

class WorkerContext:
    """Shared context for worker processes to avoid global variables"""
    def __init__(self):
        self.slide = None
        self.area_gdf = None
        self.nuc_gdf = None
        self.area_sindex = None
        self.nuc_sindex = None

# Initialize worker context
worker_ctx = WorkerContext()


# get tissue mask
def get_tissue_mask(rgb_thumbnail, method = "otsu", morph_kernel_size=3, thresh=220):
    """
    Create a binary tissue mask from an RGB thumbnail.

    Parameters
    ----------
        rgb_thumbnail (np.ndarray): The thumbnail image (RGB)
        method (str): the thresholding method ('otsu', 'adaptive', or 'simple')
        morph_kernel_size (int): kernel size for morphological closing (if > 0)
        thresh (int): threshold value used for 'simple' method

    Returns
    -------
        mask (np.ndarray): Boolean array where True indicates tissue.
    """
    if not isinstance(rgb_thumbnail, np.ndarray) or rgb_thumbnail.ndim != 3 or rgb_thumbnail.shape[2] != 3:
        raise ValueError("Input must be a 3-channel RGB image")

    # convert the RGB image to grayscale
    gray = cv2.cvtColor(rgb_thumbnail, cv2.COLOR_RGB2GRAY)

    # apply thresholding based on the selected method
    if method == "otsu":
        _, mask = cv2.threshold(gray, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    elif method == "adaptive":
        mask = cv2.adaptiveThreshold(gray, 255, cv2.ADAPTIVE_THRESH_GAUSSIAN_C, cv2.THRESH_BINARY_INV, 11, 2)
    else:
        mask = (gray < thresh).astype(np.uint8) * 255

    # if morph_kernel_size is set (> 0), perform morphological closing to fill small holes
    if morph_kernel_size > 0:
        kernel = np.ones((morph_kernel_size, morph_kernel_size), np.uint8)
        mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel)

    return (mask > 0)


def get_area_mask(roi_polygon, roi_shape, stroma_class='areastroma', cancer_class='area_cin', area_gdf=None, area_sindex=None):
    """
    Rasterize the geometries from area_gdf that intersect the ROI polygon
    to create stroma and cancer masks.

    Parameters:
    -----------
      roi_polygon (shapely.geometry.Polygon): ROI polygon in slide coordinate.
      roi_shape (tuple): (height, width) of the ROI in pixels
      stroma_class (str): class name for stroma areas
      cancer_class (str): class name for cancer areas

    Returns:
    --------
      stromal_mask, cancer_mask (np.array): Boolean arrays
    """

    # get inputs from worker context if not provided
    area_gdf = area_gdf if area_gdf is not None else worker_ctx.area_gdf
    area_sindex = area_sindex if area_sindex is not None else worker_ctx.area_sindex

    if area_gdf is None or len(area_gdf) == 0:
        return np.zeros(roi_shape, dtype=bool), np.zeros(roi_shape, dtype=bool)

    if area_sindex is None:
        area_sindex = area_gdf.sindex

    # use spatial index to get candidate geometries quickly
    candidate_idx = list(area_sindex.intersection(roi_polygon.bounds))
    candidate_areas = area_gdf.iloc[candidate_idx]

    stroma_areas = candidate_areas[candidate_areas['class_name'].str.lower() == stroma_class.lower()]
    cancer_areas = candidate_areas[candidate_areas['class_name'].str.lower() == cancer_class.lower()]

    stroma_intersect = stroma_areas[stroma_areas.intersects(roi_polygon) ]
    cancer_intersect = cancer_areas[cancer_areas.intersects(roi_polygon) ]

    minx, miny, maxx, maxy = roi_polygon.bounds

    # create a transform with the bottom-left corner 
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


def get_nuclei_mask(roi_shape, full_bounds, nuc_gdf=None, nuc_sindex=None, dilation_pixels=8):
    """
    Create a boolean mask for nuclei, without overwriting the ROI pixel values.
    This way, we can exclude these nucleus pixels in edge detection.

    Parameters:
      roi_shape (tuple): (height, width) of the ROI
      full_bounds (tuple): (x_start, y_start, x_end, y_end) coordinates of the roi
      nuc_gdf (GeoDataFrame): Nuclei geometries in the same coordinate system.

    Returns:
      nuclei_mask (np.array): np.array of bool, shape=roi_shape, True where nuclei are
    """

    # Get inputs from worker context if not provided
    nuc_gdf = nuc_gdf if nuc_gdf is not None else worker_ctx.nuc_gdf
    nuc_sindex = nuc_sindex if nuc_sindex is not None else worker_ctx.nuc_sindex

    if nuc_gdf is None or len(nuc_gdf) == 0:
        return np.zeros(roi_shape, dtype=bool)

    if nuc_sindex is None:
        nuc_sindex = nuc_gdf.sindex

    x_start, y_start, x_end, y_end = full_bounds
    roi_h, roi_w = roi_shape

    # get nuclei that intersect this patch.
    roi_box = box(*full_bounds)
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
    if dilation_pixels > 0:
        kernel = np.ones((dilation_pixels, dilation_pixels), np.uint8)
        mask = cv2.dilate(mask, kernel, iterations = 1)

    # set all masked pixels to mask_value.
    return mask.astype(bool)


def remove_edge_artifacts(tissue_mask,
                          aspect_ratio_threshold_low=0.2,
                          aspect_ratio_threshold_high=5,
                          erosion_kernel = None,
                          connectivity = 8
                          ):
    """
    Remove artifacts (such as glass edges) that appear along the border of the tissue mask.


    The tissue mask border is computed by eroding the tissue mask slightly and subtracting
    the eroded version from the original. Then, connected components that overlap with this
    border and have an extreme aspect ratio are removed.

    Parameters
    ----------
    tissue_mask: binary image (uint8, values 0 and 255)
    aspect_ratio_threshold_low: lower bound for aspect ratio (components with ratio
        below this and touching the border may be artifacts)
    aspect_ratio_threshold_high: upper bound for aspect ratio (components with ratio
        above this and touching the border may be artifacts)
    erosion_kernel: kernel for the erosion operation. If None, a default 3x3 kernel is used.
    connectivity: connectivity for connected components analysis.

    Returns
    -------
    clean_mask: binary image with artifacts removed (uint8, values 0 and 255)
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

# filter out small disconnected tissue regions
def filter_tissue_components(tissue_mask, area_threshold=0):
    """
    Label the tissue mask connected components and remove small ones.

    Parameters:
      tissue_mask (np.array): binary tissue mask
      area_threshold (int): minimum area (in pixels) to keep a tissue component

    Return:
      filtered_mask (np.array): tissue mask with small components removed
      large_components (list): list of regionprops for large tissue components
    """
    # label connected components in the tissue mask
    labeled_mask = sklabel(tissue_mask, connectivity=2)
    props = regionprops(labeled_mask)
    large_components = []
    filtered_mask = np.zeros_like(tissue_mask, dtype=bool)

    for prop in props:
        # check if area is above threshold
        if prop.area >= area_threshold:
            large_components.append(prop)
            # use the bounding box of the component to update the filtered mask
            minr, minc, maxr, maxc = prop.bbox
            filtered_mask[minr:maxr, minc:maxc] |= (labeled_mask[minr:maxr, minc:maxc] == prop.label)

    return filtered_mask, large_components

def convert_roi_size_level0_to_thumbnail(roi_width_level0, slide, thumbnail):
    """
    Convert a desired ROI width (assumed square) from level-0 to thumbnail coordinates.

    Parameters:
      roi_width_level0 (int or float): Desired ROI width (in pixels) at level-0.
      slide (openslide.OpenSlide): Slide object with full-resolution dimensions.
      thumbnail (np.array): Thumbnail image array.

    Returns:
      int: ROI width in thumbnail coordinates.
    """
    slide_w, slide_h = slide.dimensions  # (width, height) at level-0
    thumb_h, thumb_w = thumbnail.shape[:2]
    scale_x = thumb_w / slide_w
    return int(round(roi_width_level0 * scale_x))


def convert_roi_thumbnail_to_level0(roi, slide, thumbnail):
    """
    Convert ROI coordinates from thumbnail to level-0 coordinates.

    Parameters:
      roi (tuple): ROI in thumbnail coordinates as (x, y, width, height).
      slide (openslide.OpenSlide): Slide object.
      thumbnail (np.array): Thumbnail image array.

    Returns:
      tuple: ROI in level-0 coordinates.
    """
    slide_w, slide_h = slide.dimensions
    thumb_h, thumb_w = thumbnail.shape[:2]
    scale_x = slide_w / thumb_w
    scale_y = slide_h / thumb_h
    x, y, w, h = roi
    x0 = int(round(x * scale_x))
    y0 = int(round(y * scale_y))
    w0 = int(round(w * scale_x))
    h0 = int(round(h * scale_y))
    return (x0, y0, w0, h0)


def convert_roi_level0_to_thumbnail(roi, slide, thumbnail):
    """
    Convert ROI coordinates from level-0 to thumbnail coordinates.

    Parameters:
      roi (tuple): ROI in level-0 coordinates as (x, y, width, height).
      slide (openslide.OpenSlide): Slide object.
      thumbnail (np.array): Thumbnail image array.

    Returns:
      tuple: ROI in thumbnail coordinates.
    """
    slide_w, slide_h = slide.dimensions
    thumb_h, thumb_w = thumbnail.shape[:2]
    scale_x = thumb_w/slide_w
    scale_y = thumb_h/slide_h
    x, y, w, h = roi
    xt = int(round(x * scale_x))
    yt = int(round(y * scale_y))
    wt = int(round(w * scale_x))
    ht = int(round(h * scale_y))
    return (xt, yt, wt, ht)


def get_bbox(tissue_mask):
    """
    Compute the overall bounding box that covers all tissue in a binary tissue mask.

    Parameters:
      tissue_mask (np.array): Binary tissue mask in thumbnail coordinates.

    Returns:
      dict: Bounding box with keys {"x_min", "y_min", "x_max", "y_max"}.
            Returns None if no tissue is found.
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

    Parameters:
      bbox (dict): Bounding box with keys "x_min", "y_min", "x_max", "y_max" (thumbnail coordinates).
      roi_width (int): ROI width (and height, square ROI).
      step_frac (float): Step size as a fraction of roi_width (e.g., 0.5 for 50% overlap).

    Returns:
      list: List of ROIs as tuples (x, y, roi_width, roi_width).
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

    Parameters:
      rois (list): List of ROIs (x, y, width, height) in the same coordinate system as tissue_mask.
      tissue_mask (np.array): Binary tissue mask.
      min_tissue_fraction (float): Minimum fraction of tissue pixels required to retain the ROI.

    Returns:
      list: Filtered list of ROIs.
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


def filter_rois_within_gdf(rois, area_gdf):
    """
    Keep only ROIs that fully lie within the tissue area polygons.

    Parameters
    ----------
    roi: list of (x, y, w, h)
        ROI windows in the same coordinates as the area_gdf
    area_gdf: GeoDataFrame
        Tissue area polygons in the same pixel CRS

    Returns
    -------
    filtered_rois: list of (x, y, w, h)
    """
    # build the union once
    area_union = area_gdf.unary_union

    # prepare it for fast repeated spatial tests
    prep_union = prep(area_union)

    kept = []
    for x, y, w, h in rois:
        roi_box = box(x, y, x+w, y+h)
        if prep_union.contains(roi_box):
            kept.append((x, y, w, h))

    # map back to the original list
    return kept


def generate_and_filter_rois(tissue_mask_thumb, slide, thumbnail,
                            roi_widths_level0, area_gdf = None,
                            step_frac=0.5, min_tissue_fraction=0):
    """
    Generate sliding-window ROIs from the overall tissue mask bounding box (in thumbnail coordinates)
    for multiple desired ROI sizes (specified at level-0). The candidate ROIs (generated in thumbnail space)
    are filtered by tissue content and then mapped back to level-0 coordinates.

    Parameters:
      tissue_mask_thumb (np.array): Binary tissue mask in thumbnail coordinates.
      slide (openslide.OpenSlide): Slide object (full-resolution).
      thumbnail (np.array): Thumbnail image.
      roi_widths_level0 (list or array): Desired ROI width(s) at level-0 (for square ROIs).
      step_frac (float): Fractional step size (e.g., 0.5 for 50% overlap).
      min_tissue_fraction (float): Minimum fraction of tissue pixels required to retain an ROI.

    Returns:
      tuple: (rois_thumb_filtered, rois_level0)
             rois_thumb_filtered is a list of ROIs in thumbnail coordinates.
             rois_level0 is a list of the corresponding ROIs in level-0 coordinates.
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

    # full-containment filter if area_gdf is provided
    if area_gdf is not None:
        rois_level0_kept = filter_rois_within_gdf(rois_level0, area_gdf)
        kept_set = set(rois_level0_kept)

        kept_pairs = [
                (rt, rl)
                for rt, rl in zip(rois_thumb_filtered, rois_level0)
                if rl in kept_set
                ]
        if kept_pairs:
            rois_thumb_filtered, rois_level0 = zip(*kept_pairs)
            rois_thumb_filtered = list(rois_thumb_filtered)
            rois_level0 = list(rois_level0)
        else:
            rois_thumb_filtered, rois_level0 = [], []

    return rois_thumb_filtered, rois_level0


def load_gdf(gdf_path):
    """
    Load a GeoDataFrame from a give file path.
    Supports GeoJSON (or any vector file readable by geopandas.read_file) and Feather files.

    Parameters
    ----------
        gdf_path (str): path to the GeoDataFrame file

    Returns
    -------
        geopandas.GeoDataFrame: the loaded GeoDataFrame.
    """
    if gdf_path.lower().endswith(".feather"):
        return gpd.read_feather(gdf_path)
    else:
        return gpd.read_file(gdf_path)

