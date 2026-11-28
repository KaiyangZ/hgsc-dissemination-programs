#!/usr/bin/env python
# coding: utf-8

import logging
import sys
from pathlib import Path
import numpy as np
import pandas as pd

from functions.stain_glb_pct_utils import compute_global_percentiles


def main():
    pixel_to_um = 0.242534722222222
    grid_widths_um = [128, 256, 512]
    grid_widths_px = np.round(np.array(grid_widths_um) / pixel_to_um).astype(int).tolist()

    df = pd.read_csv(
        sys.argv[1] if len(sys.argv) > 1 else "data/histomorphology/mrxs_gdf_stainMat_path.tsv",
        delimiter='\t'
    )
    df = df[df['stain_mat_path'].notna()].copy()
    global_pcts = compute_global_percentiles(
	    df,
	    patch_sizes=grid_widths_px,
	    patches_per_slide=50,
	    pct_lo=1,
	    pct_hi=99,
	    min_tissue_fraction=0.8,
	    thumbnail_size=(1024, 1024),
	    slide_workers=10,
	    patch_batch_size=4,
	    sample_size=10000,
	    hist_bins=512,
	    hist_range_H=(0.0, 5.0),
	    hist_range_E=(0.0, 5.0),
	    nuc_min_frac=0.01,
	    nuc_max_frac=0.8,
	    bgt_thresh_low=50,
	    bgt_thresh_high=220,
	    atf_frac=0.8
	)

    for s, ((lH, uH), (lE, uE)) in global_pcts.items():
        print(f"Patch {s}: H1/H99=({lH:.3f},{uH:.3f}), E1/E99=({lE:.3f},{uE:.3f})")

    df_out = pd.DataFrame([
        {'patch_size': s, 'p1_H': lH, 'p99_H': uH, 'p1_E': lE, 'p99_E': uE}
        for s, ((lH, uH), (lE, uE)) in global_pcts.items()
    ])

    out_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results/08_histomorphology/int/global_percentiles.csv")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df_out.to_csv(out_path, index=False)
    logging.info("Saved hybrid global percentiles to %s", out_path)


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s"
    )
    main()

