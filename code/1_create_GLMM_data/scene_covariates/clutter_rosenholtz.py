"""
Visual clutter of every scene: Feature Congestion and Subband Entropy (Rosenholtz
et al., 2007), computed with the package defaults by visual-clutter-main, a bundled
Python port of the authors' MATLAB code.
source_format records whether the scene file is PNG or JPEG.

Writes data/images/scene_covariates/clutter_rosenholtz.csv one scene at a time, so
a rerun skips the scenes already written. About 20 s per scene.

Run from this directory:
    python clutter_rosenholtz.py
"""

import sys
import time
import warnings
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")

CAPSULE = Path(__file__).resolve().parents[3]
SCENES = CAPSULE / "data" / "images" / "scenes"
# Bundled third-party package.
PKG = Path(__file__).resolve().parent / "visual-clutter-main"
OUT = CAPSULE / "data" / "images" / "scene_covariates" / "clutter_rosenholtz.csv"

sys.path.insert(0, str(PKG))
from visual_clutter import Vlc  # noqa: E402

# The scenes are PNG or JPEG files.
files = sorted([p for p in SCENES.iterdir()
                if p.suffix.lower() in (".png", ".jpg", ".jpeg")])
if not files:
    raise SystemExit(f"no scene images found under {SCENES}")

done = set()
if OUT.exists():
    done = set(pd.read_csv(OUT)["scene"])
    print(f"resuming: {len(done)} scenes already done")

OUT.parent.mkdir(parents=True, exist_ok=True)
todo = [p for p in files if p.stem not in done]
print(f"{len(files)} scenes total, {len(todo)} to compute")

t0 = time.time()
for i, p in enumerate(todo, 1):
    t = time.time()
    clt = Vlc(str(p), numlevels=3, contrast_filt_sigma=1,
              contrast_pool_sigma=3, color_pool_sigma=3)
    # pix=0: the package's display path (pix=1) uses a constant removed in Pillow 10.
    fc, _ = clt.getClutter_FC(p=1, pix=0)
    se = clt.getClutter_SE(wlevels=3, wght_chrom=0.0625)

    row = pd.DataFrame([dict(scene=p.stem, source_format=p.suffix.lower().lstrip("."),
                             feature_congestion=float(fc),
                             subband_entropy_r=float(se))])
    row.to_csv(OUT, mode="a", header=not OUT.exists(), index=False)

    el = time.time() - t0
    print(f"[{i:3d}/{len(todo)}] {p.stem:<28} FC {fc:7.4f}  SE {se:7.4f}  "
          f"({time.time()-t:4.1f}s, elapsed {el/60:.1f}m, "
          f"eta {(el/i)*(len(todo)-i)/60:.1f}m)", flush=True)

# Summary of all scenes, by source format
d = pd.read_csv(OUT)
print(f"\n{len(d)} scenes in {OUT.name}")

print("\n--- by source format ---")
print(d.groupby("source_format")[["feature_congestion", "subband_entropy_r"]]
       .agg(["count", "mean", "std"]).round(3))

