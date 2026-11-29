"""
Five low-level image statistics for every scene, used to check the content-matched
scene sets (Table S3); colorfulness and edge energy also enter Table S4 as covariates.

    luminance      mean relative luminance (sRGB linearized, Rec. 709 weights)
    rms_contrast   SD of relative luminance divided by its mean
    edge_energy    mean gradient magnitude of the relative luminance
    sf_slope       slope of log amplitude against log spatial frequency, over a
                   mid-frequency band at half resolution
    colorfulness   Hasler & Süsstrunk (2003), on the sRGB values

Writes data/images/scene_covariates/image_statistics.csv. About 60 s for 200 scenes.

Run from this directory:
    python image_statistics.py
"""

import time
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

CAPSULE = Path(__file__).resolve().parents[3]
SCENES = CAPSULE / "data" / "images" / "scenes"
OUT = CAPSULE / "data" / "images" / "scene_covariates" / "image_statistics.csv"

# sRGB -> linear, IEC 61966-2-1.
def linearise(a):
    return np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4)


def downsample2(M):
    n, m = (M.shape[0] // 2) * 2, (M.shape[1] // 2) * 2
    M = M[:n, :m]
    return 0.25 * (M[0::2, 0::2] + M[1::2, 0::2] + M[0::2, 1::2] + M[1::2, 1::2])


def sf_slope(L):
    M = downsample2(L)
    M = M - M.mean()
    A = np.abs(np.fft.fft2(M))
    n, m = A.shape
    fi = np.minimum(np.arange(n), n - np.arange(n))
    fj = np.minimum(np.arange(m), m - np.arange(m))
    fr = np.sqrt(fi[:, None] ** 2 + fj[None, :] ** 2)
    r = np.rint(fr).astype(int).ravel()        # round half to even, as R does
    a = A.ravel()
    keep = (r >= 5) & (r <= min(n, m) // 4)
    counts = np.bincount(r[keep])
    sums = np.bincount(r[keep], weights=a[keep])
    ok = counts > 0
    radius = np.nonzero(ok)[0]
    amp = sums[ok] / counts[ok]
    return float(np.polyfit(np.log(radius), np.log(amp), 1)[0])


def image_stats(path):
    a = np.asarray(Image.open(path).convert("RGB"), dtype=np.float64) / 255.0
    lin = linearise(a)
    L = 0.2126 * lin[..., 0] + 0.7152 * lin[..., 1] + 0.0722 * lin[..., 2]

    gx = (L[2:, 1:-1] - L[:-2, 1:-1]) / 2
    gy = (L[1:-1, 2:] - L[1:-1, :-2]) / 2

    R, G, B = a[..., 0], a[..., 1], a[..., 2]
    rg = R - G
    yb = 0.5 * (R + G) - B

    return dict(
        luminance=float(L.mean()),
        rms_contrast=float(L.std(ddof=1) / L.mean()),
        edge_energy=float(np.sqrt(gx ** 2 + gy ** 2).mean()),
        sf_slope=sf_slope(L),
        colorfulness=float(np.sqrt(rg.std(ddof=1) ** 2 + yb.std(ddof=1) ** 2)
                           + 0.3 * np.sqrt(rg.mean() ** 2 + yb.mean() ** 2)),
    )


files = sorted(p for p in SCENES.iterdir()
               if p.suffix.lower() in (".png", ".jpg", ".jpeg"))
assert len(files) == 200, f"expected 200 scenes, found {len(files)}"
print(f"computing 5 statistics for {len(files)} scenes")

t0 = time.time()
rows = []
for i, f in enumerate(files, 1):
    rows.append(dict(scene=f.stem, **image_stats(f)))
    if i % 50 == 0:
        print(f"  {i:3d}/{len(files)}  ({time.time() - t0:.0f} s)")

out = pd.DataFrame(rows)
OUT.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT, index=False)
print(f"\nwrote {OUT}  ({len(out)} scenes, {time.time() - t0:.0f} s)")
print(out.drop(columns="scene").describe().loc[["mean", "std", "min", "max"]].round(4))
