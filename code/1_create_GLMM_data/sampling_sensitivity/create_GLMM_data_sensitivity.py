"""
The model input rebuilt at two smaller sampling scales, 2 and 1 degrees (Figure S3).
As 3 degrees does in the main analysis, the scale sets both the window over which
the predictors are averaged and the minimum distance of each non-fixated location
from every fixation in its scene. Everything else is unchanged.

Writes GLMM_data_2dva.csv and GLMM_data_1dva.csv beside GLMM_data.csv.

Run from this directory:
    python create_GLMM_data_sensitivity.py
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
# Window diameter and exclusion distance, in pixels, by output file suffix.
SENSITIVITY_SCALES = {
    "2dva": int(round(WINDOW_PX * 2 / 3)),   # 77 px, approximately 2 degrees
    "1dva": int(round(WINDOW_PX * 1 / 3)),   # 38 px, approximately 1 degree
}
FEATURES = ["meaning", "salience"]
PREDICTORS = ["meaning", "salience", "center_proximity"]

MIN_FIXATIONS = 10                 # scene-exclusion criteria of the main analysis
MIN_ENGAGED_MS = 2000

RANDOM_SEED = 1

BLOCKS = [
    dict(monkey="Vennie", block="093025_block1"),
    dict(monkey="Isaac", block="100225_block1"),
]


def load_analysed_fixations(secondary_dir):
    """Rebuild the fixation set behind GLMM_data.csv, with the notebook's exclusions."""
    df = pd.read_csv(secondary_dir / "fixations_data.csv")

    df = df[~df["Scene"].str.startswith("practice_")]
    df = df[df["FixationNumber"] != 1]
    df["FixationNumber"] = df["FixationNumber"] - 1
    df = df.reset_index(drop=True)
    df["Fixated"] = 1.0
    df["Duration"] = pd.to_numeric(df["Duration"], errors="coerce")

    fixations_per_scene = df.groupby("Scene").size()
    duration_per_scene = df.groupby("Scene")["Duration"].sum()
    remove = (set(fixations_per_scene[fixations_per_scene < MIN_FIXATIONS].index) |
              set(duration_per_scene[duration_per_scene < MIN_ENGAGED_MS].index))

    clean = df[~df["Scene"].isin(remove)].copy()
    clean["Engagement"] = clean["Scene"].map(clean.groupby("Scene")["Duration"].sum())
    return clean.reset_index(drop=True)


def draw_non_fixated(own_fix, rng, min_dist):
    """Uniform over the image, at least `min_dist` px from every fixation in the scene."""
    height, width = IMAGE_SIZE
    out = np.empty((len(own_fix), 2), dtype=int)
    for i in range(len(own_fix)):
        while True:
            x = rng.integers(0, width)
            y = rng.integers(0, height)
            if np.hypot(x - own_fix[:, 0], y - own_fix[:, 1]).min() >= min_dist:
                out[i] = (x, y)
                break
    return out


def extract_map_values(df, center_map, mask):
    """Mean feature-map value in the sampling window at each location."""
    values = {f: np.zeros(len(df)) for f in FEATURES}

    for scene in df["Scene"].unique():
        idx = df.index[df["Scene"] == scene]
        x = df.loc[idx, "x"].to_numpy(dtype=int)
        y = df.loc[idx, "y"].to_numpy(dtype=int)
        for f in FEATURES:
            fmap = np.load(MAPS_DIR / f"{f}_{IMAGE_SIZE_STR}" / f"{scene}.npz")["array"]
            values[f][idx] = cv2.filter2D(fmap, -1, mask)[y, x]

    out = pd.DataFrame(values, index=df.index)
    cp = cv2.filter2D(center_map, -1, mask)
    out["center_proximity"] = cp[df["y"].to_numpy(dtype=int),
                                 df["x"].to_numpy(dtype=int)]
    return out


def main():
    print(f"Main-analysis scale: {WINDOW_PX} px window and exclusion")
    for key, px in SENSITIVITY_SCALES.items():
        print(f"Sensitivity scale {key}: {px} px window and exclusion")
    print()

    center_map = center_proximity_map(IMAGE_SIZE)

    for spec in BLOCKS:
        secondary = (CAPSULE / "data" / "recordings" / spec["monkey"] /
                     spec["block"] / "secondary_data")
        print(f"{spec['monkey']} / {spec['block']}")

        published = pd.read_csv(secondary / "GLMM_data.csv")
        fixated = load_analysed_fixations(secondary)

        # Check that the rebuilt fixation set matches GLMM_data.csv.
        pub_fix = (published[published["Fixated"] == 1]
                   .sort_values(["Scene", "FixationNumber"]).reset_index(drop=True))
        own_fix = (fixated.sort_values(["Scene", "FixationNumber"])
                   .reset_index(drop=True))
        assert len(pub_fix) == len(own_fix), (len(pub_fix), len(own_fix))
        for col in ["Scene", "FixationNumber", "x", "y"]:
            assert (pub_fix[col].to_numpy() == own_fix[col].to_numpy()).all(), col
        print(f"  fixation set reproduced: {len(own_fix)} fixations, "
              f"{own_fix['Scene'].nunique()} scenes")

        subject = int(fixated["Subject"].iloc[0])
        fix_by_scene = {s: g[["x", "y"]].to_numpy(dtype=int)
                        for s, g in fixated.groupby("Scene")}

        for key, scale_px in SENSITIVITY_SCALES.items():

            mask = define_mask(scale_px)
            mask = mask / np.sum(mask)

            # Seeded per scale, so each scale is reproducible on its own.
            rng = np.random.default_rng(RANDOM_SEED)
            frames = []
            for scene, g in fixated.groupby("Scene"):
                g = g.sort_values("FixationNumber")
                xy = draw_non_fixated(fix_by_scene[scene], rng, scale_px)
                frames.append(pd.DataFrame({
                    "Subject": subject, "Scene": scene,
                    "FixationNumber": g["FixationNumber"].to_numpy(),
                    "x": xy[:, 0], "y": xy[:, 1], "Fixated": 0.0}))
            ctrl = pd.concat(frames, ignore_index=True)

            data = pd.concat(
                [own_fix[["Subject", "Scene", "FixationNumber", "x", "y", "Fixated"]],
                 ctrl],
                ignore_index=True)
            data = data.sort_values(["Scene", "FixationNumber", "Fixated"]).reset_index(drop=True)

            # Check that no non-fixated location is closer than the scale to a fixation.
            nearest = np.concatenate([
                np.hypot(g.loc[g.Fixated == 0, "x"].to_numpy()[:, None] - fix_by_scene[s][None, :, 0],
                         g.loc[g.Fixated == 0, "y"].to_numpy()[:, None] - fix_by_scene[s][None, :, 1]
                         ).min(axis=1)
                for s, g in data.groupby("Scene")])
            assert nearest.min() >= scale_px, (key, nearest.min())

            raw = extract_map_values(data, center_map, mask)
            for c in PREDICTORS:
                data[c] = (raw[c] - raw[c].mean()) / raw[c].std()

            # Added so the file has the columns GLMM_analysis.Rmd expects.
            data["Familiarity"] = np.where(data["Scene"].str.startswith("familiar_"), 1, 0)

            path = secondary / f"GLMM_data_{key}.csv"
            data.to_csv(path, index=False)
            print(f"  {key}: closest non-fixated location {nearest.min():.1f} px "
                  f"(limit {scale_px} px) -> {path.name} ({len(data)} rows)")
        print()


if __name__ == "__main__":
    main()
