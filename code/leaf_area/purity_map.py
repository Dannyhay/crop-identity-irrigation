"""Where are the fields? Per-pixel rotation signal (maize-year minus soybean-year WDRVI, DOY 160-200) and peak-season WDRVI, on each grid."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, CODE_SURFACE + ""); from r1_common import crop_years
MZ, SY = crop_years("US-Ne2", "US-Ne3", "maize"), crop_years("US-Ne2", "US-Ne3", "soy")
def load(s):
    z = np.load(RES_LAI + f"/cube_{s}.npz"); d = pd.to_datetime(z["dates"])
    red, nir, rel, cd = z["red"] * 1e-4, z["nir"] * 1e-4, z["rel"], z["cdoy"]
    w = (0.1 * nir - red) / (0.1 * nir + red); w[~np.isin(rel, [0, 1])] = np.nan
    # actual acquisition day of year (composite DOY); handle year wrap in late-Dec composites
    doy = cd.copy(); doy[doy < 0] = np.nan
    yr = np.repeat(d.year.values[:, None, None], 33, 1).repeat(33, 2).astype(float)
    return d, w, doy, yr, json.loads(str(z["towers"]))
fig, ax = plt.subplots(2, 2, figsize=(9, 8.5))
for c, s in enumerate(("US-Ne2", "US-Ne3")):
    d, w, doy, yr, tw = load(s)
    early = (doy >= 160) & (doy <= 200); peak = (doy >= 182) & (doy <= 243)
    def m(mask, years): sel = mask & np.isin(yr, years); x = np.where(sel, w, np.nan); return np.nanmean(x, 0)
    rot = m(early, MZ) - m(early, SY); pk = m(peak, MZ + SY)
    for r, (img, lab, cm, vr) in enumerate(((rot, "maize-year − soybean-year WDRVI, DOY 160–200", "RdBu_r", (-0.6, 0.6)), (pk, "July–August WDRVI (all matched years)", "viridis", (-0.2, 0.7)))):
        a = ax[r, c]; h = a.imshow(img, cmap=cm, vmin=vr[0], vmax=vr[1]); plt.colorbar(h, ax=a, shrink=0.8)
        for t, p in tw.items():
            if p: a.plot(p[1], p[0], "k^", ms=8, mfc="none", mew=1.5); a.text(p[1] + 0.8, p[0] - 0.8, t[3:], fontsize=9, weight="bold")
        a.set_title(f"{s} grid: {lab}", fontsize=8.5); a.set_xticks([]); a.set_yticks([])
        np.save(RES_LAI + f"/{['rot','peak'][r]}_{s}.npy", img)
    for t, p in tw.items():
        if p: i, j = p; print(s, "grid", t, "rotation signal 3x3:\n", np.round(rot[i-1:i+2, j-1:j+2], 2), "\n peak 3x3:\n", np.round(pk[i-1:i+2, j-1:j+2], 2))
plt.suptitle("Pixel purity: 250 m pixels around each tower (triangle). Rotation fields (Ne2, Ne3) are red; continuous maize (Ne1) is neutral.", fontsize=9)
plt.tight_layout(); plt.savefig(RES_LAI + "/FigL1_pixel_purity.png", dpi=170)
