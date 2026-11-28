#!/usr/bin/env python
# coding: utf-8

import sys
from pathlib import Path
import geopandas as gpd
from cellseg_gsontools.geometry import shape_metric
import numpy as np
from shapely.geometry import Polygon


def axis_len(coords):
    """
    Given the exterior.coords of a rectangular polygon (5 points,
    with the first == last), return (major_length, minor_length).
    """
    # turn into an (Nx2) array
    pts = np.array(coords)
    # compute edge lengths between successive points
    segs = pts[1:] - pts[:-1]
    lens = np.hypot(segs[:,0], segs[:,1])
    # the rectangle has two unique edge‐lengths, each repeated twice
    u = np.unique(np.round(lens, 6))  # round to avoid floating noise
    if len(u) == 1:
        major = minor = float(u[0])
    else:
        minor, major = float(u[0]), float(u[-1])
    return major, minor


def eccentricity(polygon: Polygon, **kwargs) -> float:
    """Compute the eccentricity of a polygon.

    Uses the minimum rotated rectangle; larger values indicate elongation.

    **Eccentricity:**
    $$
    \\sqrt{1 - \\frac{\\text{minor axis}^2}{\\text{major axis}^2}}
    $$

    Parameters:
        polygon (Polygon):
            Input shapely polygon object.

    Returns:
        float:
            The eccentricity value of a polygon between 0-1.
    """
    mrr = polygon.minimum_rotated_rectangle.exterior.coords
    major_ax, minor_ax = axis_len(mrr)
    eccentricity = np.sqrt(1 - (minor_ax**2 / major_ax**2))
    return eccentricity


def fractal_dimension(polygon: Polygon, **kwargs) -> float:
    """Compute the fractal dimension of a polygon.

    Note:
        The fractal dimension is the rate at which the perimeter of an
        object increases as the measurement scale is reduced. The fractal
        dimension produces a single numeric value that summarizes the
        irregularity of "roughness" of the feature boundary.
        - [Wirth](http://www.cyto.purdue.edu/cdroms/micro2/content/education/wirth10.pdf)


    **Fractal dimension:**
    $$
    2 \\times \\frac{\\log(\\frac{P_{poly}}{4})}{\\log(A_{poly})}
    $$

    where $P_{poly}$ is the perimeter of the polygon and $A_{poly}$ is the area of the
    polygon.

    Parameters:
        polygon (Polygon):
            Input shapely polygon object.

    Returns:
        float:
            The fractal dimension value of a polygon.
    """
    perimeter = polygon.length
    area = polygon.area

    return (2 * np.log(perimeter / 4)) / np.log(area)

def main():
    if len(sys.argv) < 3:
        raise SystemExit("Usage: python 03_nuclear_morphology.py <slide_name> <cells.feather> [out_dir]")
    out_dir = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("results/08_histomorphology/raw/nuclear_morphology")
    out_dir.mkdir(parents=True, exist_ok=True)

    slide_name = str(sys.argv[1])
    cell_path = str(sys.argv[2])

    # read cell
    print('reading cell gdf...')
    cell_gdf = gpd.read_feather(cell_path)
    cell_gdf.set_crs(epsg=4328, inplace=True, allow_override=True)

    # compute cell shape parameters
    metrics = [
        "area",
        "solidity",
        "major_axis_len",
        "major_axis_angle",
        "minor_axis_len",
        "minor_axis_angle",
        "convexity",
        "compactness",
        "circularity",
        "elongation",
        "equivalent_rectangular_index",
        "rectangularity",
        "squareness",
        "sphericity",
        "shape_index"
    ]


    shape = shape_metric(
        cell_gdf,
        metrics = metrics,
        parallel=True
    )


    # compute perimeter
    metrics.append("perimeter")
    shape["perimeter"] = shape.geometry.length


    metrics.append("eccentricity")
    shape["eccentricity"] = shape.geometry.apply(eccentricity)

    metrics.append("fractal_dimension")
    shape["fractal_dimension"] = shape.geometry.apply(fractal_dimension)

    shape_df = shape[['id', 'class_name'] + metrics]

    shape_df.to_csv(out_dir / f"{slide_name}.csv", index = False)


if __name__ == "__main__":
    main()
