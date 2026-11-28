#!/usr/bin/env python
# coding: utf-8


import logging
from pathlib import Path
import sys

from functions.stain_utils import build_slide_matrices

# configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s"
)

def main():
    if len(sys.argv) < 5:
        raise SystemExit(
            "Usage: python 06_estimate_stain_matrices.py "
            "<slide_name> <slide_path> <area_path> <nuc_path> [out_dir]"
        )

    slide_name = str(sys.argv[1])
    slide_path = str(sys.argv[2])
    area_path = str(sys.argv[3])
    nuc_path = str(sys.argv[4])
    out_dir = Path(sys.argv[5]) if len(sys.argv) > 5 else Path("results/08_histomorphology/raw/stain_matrices")
    out_dir.mkdir(parents=True, exist_ok=True)

    out_path = out_dir / f"{slide_name}.csv"

    ok = build_slide_matrices(
        slide_path=slide_path,
        out_path=str(out_path),
        area_path=area_path,
        nuc_path=nuc_path,
        unwanted_classes=["areahemorragia", "serum", "areaomentum"],
        thumbnail_size=(1024, 1024),
        tissue_mask_method="otsu",
        morph_kernel_size=3,
        tissue_threshold=0.8,
        thumb_patch_size=4,
        patches_per_slide=200,
        candidate_factor=2,
        min_nuc_frac=0.01,
        max_nuc_frac=1.0,
        num_workers=6,
        bgt_thresh_low=50,
        bgt_thresh_high=220,
        atf_frac=0.10,
        alpha=0.1,
        beta=0.15,
        max_pixels=100000,
        min_valid=1000,
        batch_size=100,
        od_sample_size=5000,
        seed=42,
        ordering_patch_size=512,
        ordering_max_patches=12
    )

    if not ok:
        logging.warning("Failed to write stain matrix for slide %s", slide_name)


if __name__ == "__main__":
    main()
