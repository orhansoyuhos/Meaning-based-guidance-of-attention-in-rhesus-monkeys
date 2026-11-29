"""
GLMM_data.csv with meaning, salience and center proximity z-scored over every pixel
position of every analyzed scene instead of over the sampled locations. Each
predictor is computed as at the sampled locations (mean map value in the 3-degree
window); rows and other columns are unchanged.

Writes GLMM_data_wholeimage.csv beside GLMM_data.csv.

Run from this directory:
    python create_GLMM_data_wholeimage.py
"""

import sys
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "helper_fun"))
from fun_VClab import center_proximity_map, define_mask

# Parameters, as in create_GLMM_data_<monkey>.ipynb

CAPSULE = Path(__file__).resolve().parents[3]
MAPS_DIR = CAPSULE / "data" / "images" / "maps"

IMAGE_SIZE = (1080, 1440)          # height, width
IMAGE_SIZE_STR = "1440x1080"
WINDOW_PX = 115                    # approximately 3 degrees, main-analysis scale
FEATURES = ["meaning", "salience"]
PREDICTORS = ["meaning", "salience", "center_proximity"]

BLOCKS = [
    dict(monkey="Vennie", block="093025_block1"),
    dict(monkey="Isaac", block="100225_block1"),
]


class RunningMoments:
    """Pooled mean and standard deviation accumulated one array at a time."""

    def __init__(self):
        self.n = 0
        self.total = 0.0
        self.total_sq = 0.0

    def add(self, values):
        values = values.astype(np.float64, copy=False)
        self.n += values.size
        self.total += float(values.sum())
        self.total_sq += float(np.square(values).sum())

    def mean(self):
        return self.total / self.n

    def sd(self):
        # ddof = 1, as pandas .std() in the notebook
        return float(np.sqrt((self.total_sq - self.n * self.mean() ** 2) / (self.n - 1)))


def main():

    mask = define_mask(WINDOW_PX)
    mask = mask / np.sum(mask)
    center_windowed = cv2.filter2D(center_proximity_map(IMAGE_SIZE), -1, mask)

    for spec in BLOCKS:
        secondary = (CAPSULE / "data" / "recordings" / spec["monkey"] /
                     spec["block"] / "secondary_data")
        print(f"{spec['monkey']} / {spec['block']}")

        published = pd.read_csv(secondary / "GLMM_data.csv")
        scenes = sorted(published["Scene"].unique())

        raw = {p: np.zeros(len(published)) for p in PREDICTORS}
        whole = {p: RunningMoments() for p in PREDICTORS}

        for k, scene in enumerate(scenes):
            idx = published.index[published["Scene"] == scene]
            x = published.loc[idx, "x"].to_numpy(dtype=int)
            y = published.loc[idx, "y"].to_numpy(dtype=int)
            for f in FEATURES:
                fmap = np.load(MAPS_DIR / f"{f}_{IMAGE_SIZE_STR}" / f"{scene}.npz")["array"]
                windowed = cv2.filter2D(fmap, -1, mask)
                raw[f][idx] = windowed[y, x]
                whole[f].add(windowed)
            raw["center_proximity"][idx] = center_windowed[y, x]
            print(f"\r  scene {k + 1}/{len(scenes)}", end="", flush=True)
        print()
        # the center proximity map is the same image for every scene
        whole["center_proximity"].add(center_windowed)

        out = published.copy()
        for p in PREDICTORS:
            # Check that GLMM_data.csv holds the sample-based z-score of these values.
            z_published = (raw[p] - raw[p].mean()) / pd.Series(raw[p]).std()
            assert np.abs(z_published - published[p].to_numpy()).max() < 1e-6, p

            mean_image, sd_image = whole[p].mean(), whole[p].sd()
            out[p] = (raw[p] - mean_image) / sd_image
            print(f"  {p:17s} sampled mean {raw[p].mean():8.4f} sd {pd.Series(raw[p]).std():8.4f} | "
                  f"whole image mean {mean_image:8.4f} sd {sd_image:8.4f} "
                  f"({whole[p].n / 1e6:.0f} M positions)")

        path = secondary / "GLMM_data_wholeimage.csv"
        out.to_csv(path, index=False)
        print(f"  -> {path.name} ({len(out)} rows, {len(scenes)} scenes)\n")


if __name__ == "__main__":
    main()
