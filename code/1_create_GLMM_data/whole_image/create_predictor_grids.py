"""
The three predictors on the 40 px grid of the fixation density maps, for every
scene, so the Fixation model can be evaluated over the whole image. Each predictor
is computed as at the sampled locations (mean map value in the 3-degree window)
and averaged within each bin.

Writes:
  data/images/predictor_grids/predictor_grids_3deg.csv
      one row per scene and bin, raw values
  data/recordings/pooled/secondary_data/predictor_scaling.csv
      the mean and SD of each predictor over each subject's sampled locations,
      the standardization the models were fitted with

Run from this directory:
    python create_predictor_grids.py
"""

import sys
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "helper_fun"))
from fun_VClab import center_proximity_map, define_mask

# Parameters, as in create_GLMM_data_<monkey>.ipynb and the density-map chunk

CAPSULE = Path(__file__).resolve().parents[3]
MAPS_DIR = CAPSULE / "data" / "images" / "maps"
GRID_DIR = CAPSULE / "data" / "images" / "predictor_grids"

IMAGE_SIZE = (1080, 1440)          # height, width
IMAGE_SIZE_STR = "1440x1080"
WINDOW_PX = 115                    # approximately 3 degrees, main-analysis scale
BIN_PX = 40                        # density-map bin, as the Rmd chunk sets it
FEATURES = ["meaning", "salience"]
PREDICTORS = ["meaning", "salience", "center_proximity"]

BLOCKS = [
    dict(monkey="Vennie", block="093025_block1", label="Monkey V"),
    dict(monkey="Isaac", block="100225_block1", label="Monkey I"),
]


def bin_mean(full_map):
    """Average a full-resolution map within each bin of the density-map grid."""
    ny = int(np.ceil(IMAGE_SIZE[0] / BIN_PX))
    nx = int(np.ceil(IMAGE_SIZE[1] / BIN_PX))
    out = np.zeros((ny, nx))
    for i in range(ny):
        for j in range(nx):
            out[i, j] = full_map[i * BIN_PX:(i + 1) * BIN_PX,
                                 j * BIN_PX:(j + 1) * BIN_PX].mean()
    return out


def main():

    mask = define_mask(WINDOW_PX)
    mask = mask / np.sum(mask)
    center_full = cv2.filter2D(center_proximity_map(IMAGE_SIZE), -1, mask)
    center_grid = bin_mean(center_full)

    # 1. The grids, for every scene
    scenes = sorted(p.stem for p in (MAPS_DIR / f"meaning_{IMAGE_SIZE_STR}").glob("*.npz"))
    ny, nx = center_grid.shape
    rows, cols = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")

    frames = []
    for k, scene in enumerate(scenes):
        grids = {}
        for f in FEATURES:
            fmap = np.load(MAPS_DIR / f"{f}_{IMAGE_SIZE_STR}" / f"{scene}.npz")["array"]
            # No cast to float: the pipeline filters each map in its own dtype.
            grids[f] = bin_mean(cv2.filter2D(fmap, -1, mask))
        frames.append(pd.DataFrame({
            "scene": scene,
            "row": rows.ravel() + 1,          # 1-based, as GLMM_analysis.Rmd indexes maps
            "col": cols.ravel() + 1,
            "meaning": grids["meaning"].ravel(),
            "salience": grids["salience"].ravel(),
            "center_proximity": center_grid.ravel()}))
        print(f"\r  scene {k + 1}/{len(scenes)}", end="", flush=True)
    print()

    GRID_DIR.mkdir(exist_ok=True)
    grid_path = GRID_DIR / "predictor_grids_3deg.csv"
    pd.concat(frames, ignore_index=True).to_csv(grid_path, index=False,
                                                float_format="%.6g")
    print(f"{len(scenes)} scenes x {ny * nx} bins -> {grid_path.name} "
          f"({grid_path.stat().st_size / 1e6:.1f} MB)")

    # 2. The standardization each subject's models were fitted with
    scaling = []
    for spec in BLOCKS:
        secondary = (CAPSULE / "data" / "recordings" / spec["monkey"] /
                     spec["block"] / "secondary_data")
        glmm = pd.read_csv(secondary / "GLMM_data.csv")
        raw = {p: np.zeros(len(glmm)) for p in PREDICTORS}
        for scene in sorted(glmm["Scene"].unique()):
            idx = glmm.index[glmm["Scene"] == scene]
            x = glmm.loc[idx, "x"].to_numpy(dtype=int)
            y = glmm.loc[idx, "y"].to_numpy(dtype=int)
            for f in FEATURES:
                fmap = np.load(MAPS_DIR / f"{f}_{IMAGE_SIZE_STR}" / f"{scene}.npz")["array"]
                raw[f][idx] = cv2.filter2D(fmap, -1, mask)[y, x]
            raw["center_proximity"][idx] = center_full[y, x]

        for p in PREDICTORS:
            mean, sd = float(raw[p].mean()), float(pd.Series(raw[p]).std())
            # Check that GLMM_data.csv holds the z-score of these values.
            err = float(np.abs((raw[p] - mean) / sd - glmm[p].to_numpy()).max())
            assert err < 1e-6, (spec["label"], p, err)
            scaling.append(dict(monkey=spec["label"], predictor=p, mean=mean, sd=sd,
                                n_sampled_locations=len(glmm)))
            print(f"  {spec['label']} {p:17s} mean {mean:8.4f}  sd {sd:8.4f}  "
                  f"(z-scores reproduced to {err:.1e})")

    scaling_path = (CAPSULE / "data" / "recordings" / "pooled" / "secondary_data" /
                    "predictor_scaling.csv")
    pd.DataFrame(scaling).to_csv(scaling_path, index=False)
    print(f"-> {scaling_path.name}")


if __name__ == "__main__":
    main()
