"""
Within-scene correlation of the meaning and salience maps, one value per scene:
the Pearson correlation of the two maps across all pixels, at native resolution.

Writes data/images/scene_covariates/meaning_salience_correlation.csv (monkey,
scene, familiarity, ms_corr).

Run from this directory:
    python meaning_salience_correlation.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

CAPSULE = Path(__file__).resolve().parents[3]
MAPS_DIR = CAPSULE / "data" / "images" / "maps"
STATS = CAPSULE / "data" / "images" / "scene_covariates" / "scene_statistics.csv"
OUT = CAPSULE / "data" / "images" / "scene_covariates" / "meaning_salience_correlation.csv"

IMAGE_SIZE_STR = "1440x1080"


def feature_map(feature, scene):
    m = np.load(MAPS_DIR / f"{feature}_{IMAGE_SIZE_STR}" / f"{scene}.npz")["array"]
    return m.astype(np.float64)


cache = {}


def ms_corr(scene):
    if scene not in cache:
        a = feature_map("meaning", scene).ravel()
        b = feature_map("salience", scene).ravel()
        cache[scene] = float(np.corrcoef(a, b)[0, 1])
    return cache[scene]


# Scenes and familiarity labels from scene_statistics.csv, so both files cover the same scenes.
sc = pd.read_csv(STATS)

rows = []
for _, r in sc.iterrows():
    rows.append(dict(monkey=r["monkey"], scene=r["scene"],
                     familiarity=r["familiarity"], ms_corr=ms_corr(r["scene"])))

out = pd.DataFrame(rows)
OUT.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT, index=False)

# Familiar minus unfamiliar difference, in between-scene SD units, for r and Fisher z.
for monkey in out["monkey"].unique():
    d = out[out["monkey"] == monkey]
    fam = d.loc[d["familiarity"] == "Familiar", "ms_corr"]
    unf = d.loc[d["familiarity"] == "Unfamiliar", "ms_corr"]
    z = np.arctanh(d["ms_corr"])
    zf = np.arctanh(fam)
    zu = np.arctanh(unf)

    print(f"\n================ {monkey}  ({len(d)} scenes) ================")
    print(f"  all scenes      r  mean {d['ms_corr'].mean():+.3f}  "
          f"SD {d['ms_corr'].std():.3f}  "
          f"range [{d['ms_corr'].min():+.3f}, {d['ms_corr'].max():+.3f}]")
    print(f"  familiar   n={len(fam):3d}  r {fam.mean():+.3f}   "
          f"unfamiliar n={len(unf):3d}  r {unf.mean():+.3f}")
    print(f"  difference (familiar - unfamiliar)")
    print(f"    raw r     {fam.mean() - unf.mean():+.3f}   "
          f"= {(fam.mean() - unf.mean()) / d['ms_corr'].std():+.2f} between-scene SD")
    print(f"    Fisher z  {zf.mean() - zu.mean():+.3f}   "
          f"= {(zf.mean() - zu.mean()) / z.std():+.2f} between-scene SD")
    u = mannwhitneyu(fam, unf, alternative="two-sided")
    print(f"    Mann-Whitney p = {u.pvalue:.4f}")

print(f"\nwrote {OUT}")
