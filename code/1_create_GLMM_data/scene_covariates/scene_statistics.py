"""
Scene-level statistics of the meaning and salience maps, one row per analyzed scene
per animal: the mean of the meaning map and the within-scene SD of each map,
computed over the whole map at native resolution.

The mean of the salience map is not written: the salience maps are normalized per
scene, so their means are not comparable across scenes.

Writes data/images/scene_covariates/scene_statistics.csv.

Run from this directory:
    python scene_statistics.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

CAPSULE = Path(__file__).resolve().parents[3]
MAPS_DIR = CAPSULE / "data" / "images" / "maps"
OUT = CAPSULE / "data" / "images" / "scene_covariates" / "scene_statistics.csv"

IMAGE_SIZE_STR = "1440x1080"
FEATURES = ["meaning", "salience"]

BLOCKS = [
    dict(monkey="Monkey V", dir="Vennie/093025_block1"),
    dict(monkey="Monkey I", dir="Isaac/100225_block1"),
]

cache = {}


def scene_stats(scene):
    """SD of each map for one scene, plus the mean of the meaning map."""
    if scene in cache:
        return cache[scene]
    out = {}
    for f in FEATURES:
        m = np.load(MAPS_DIR / f"{f}_{IMAGE_SIZE_STR}" / f"{scene}.npz")["array"]
        m = m.astype(np.float64)
        if f != "salience":
            out[f"{f}_mean"] = float(m.mean())
        out[f"{f}_sd"] = float(m.std())
    cache[scene] = out
    return out


rows = []
for spec in BLOCKS:
    df = pd.read_csv(CAPSULE / "data" / "recordings" / spec["dir"] /
                     "secondary_data" / "GLMM_data.csv")
    scenes = df.groupby("Scene").agg(Familiarity=("Familiarity", "first")).reset_index()
    for _, r in scenes.iterrows():
        rows.append(dict(
            monkey=spec["monkey"], scene=r["Scene"],
            familiarity="Familiar" if r["Familiarity"] == 1 else "Unfamiliar",
            **scene_stats(r["Scene"])))

out = pd.DataFrame(rows)
OUT.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT, index=False)

# Familiar minus unfamiliar difference of each statistic, in between-scene SD units.
for monkey in out["monkey"].unique():
    d = out[out["monkey"] == monkey]
    print(f"\n================ {monkey}  ({len(d)} scenes) ================")
    for col in ["meaning_mean", "meaning_sd", "salience_sd"]:
        g = d.groupby("familiarity")[col]
        fam, unf = g.mean().get("Familiar"), g.mean().get("Unfamiliar")
        print(f"  {col:<15} familiar {fam:9.4f}   unfamiliar {unf:9.4f}   "
              f"difference {(fam - unf) / d[col].std():+.2f} between-scene SD")

print(f"\nwrote {OUT}")
