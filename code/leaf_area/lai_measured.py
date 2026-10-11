"""Measured (destructive) green LAI, NACP MCI crop dataset (Gitelson/Suyker, ORNL DAAC 1217), Mead fields 1-3, 2001-2008.
(1) July-August mean green LAI per field-year and irrigated-minus-rainfed contrast by crop.
(2) Calibrate MODIS MOD13Q1 WDRVI (pure 3x3 pixels, Ne2/Ne3) to measured green LAI, per crop, leave-one-year-out; extend to 2001-2024."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd, sys
sys.path.insert(0, CODE_SURFACE + ""); from r1_common import crop_years
d = pd.read_csv(RES_LAI + "/nacp_mci_clean.csv"); d = d.dropna(subset=["LAIgreen"])
d["site"] = d.Field.map({1: "US-Ne1", 2: "US-Ne2", 3: "US-Ne3"}); d["crop"] = d.Crop.map({"Corn": "maize", "Bt Corn": "maize", "Soybean": "soy"})
def ja_mean(g):
    g = g.sort_values("DOY"); doy = np.arange(182, 244)
    if g.DOY.min() > 190 or g.DOY.max() < 235: return np.nan
    return float(np.interp(doy, g.DOY, g.LAIgreen).mean())
J = d.groupby(["site", "Year"]).apply(lambda g: pd.Series({"crop": g.crop.iloc[0], "LAIg_JA": ja_mean(g), "LAIg_max": g.LAIgreen.max(), "LAI_tot_max": g.LAI.max()})).reset_index()
print(J.round(2).to_string())
W = J.pivot(index="Year", columns="site", values="LAIg_JA"); W["crop"] = J[J.site == "US-Ne2"].set_index("Year").crop
W["dLAI_irr_rain"] = W["US-Ne2"] - W["US-Ne3"]; W["dLAI_Ne1_Ne3"] = W["US-Ne1"] - W["US-Ne3"]
print("\nJuly-August green LAI, Ne2 - Ne3:\n", W.round(2).to_string())
print(W.groupby("crop")[["US-Ne2", "US-Ne3", "dLAI_irr_rain"]].mean().round(2))
# ---- calibration
vi = pd.read_csv(RES_LAI + "/vi_timeseries_tower.csv")
cal = []
for s in ("US-Ne2", "US-Ne3"):
    v = vi[vi.site == s]
    for _, r in d[(d.site == s)].iterrows():
        x = v[v.year == r.Year].sort_values("doy")
        if len(x) < 3 or not (x.doy.min() <= r.DOY <= x.doy.max()): continue
        near = np.abs(x.doy - r.DOY).min()
        if near > 12: continue
        cal.append(dict(site=s, year=r.Year, doy=r.DOY, crop=r.crop, lai=r.LAIgreen, wdrvi=float(np.interp(r.DOY, x.doy, x.wdrvi)), evi=float(np.interp(r.DOY, x.doy, x.evi)), tm_wdrvi=r.TM_WDRVI_1))
C = pd.DataFrame(cal); C.to_csv(RES_LAI + "/lai_calibration_pairs.csv", index=False)
out = {}
for c in ("maize", "soy"):
    x = C[C.crop == c]
    for form in ("lin", "exp"):
        f = (lambda w, y: np.polyfit(w, y, 1)) if form == "lin" else (lambda w, y: np.polyfit(w, np.log(np.clip(y, .05, None)), 1))
        p_ = (lambda b, w: np.polyval(b, w)) if form == "lin" else (lambda b, w: np.exp(np.polyval(b, w)))
        pred = np.full(len(x), np.nan)
        for y in x.year.unique():
            tr, te = x.year != y, x.year == y; b = f(x.wdrvi[tr], x.lai[tr]); pred[te.values] = p_(b, x.wdrvi[te])
        rmse = float(np.sqrt(np.mean((pred - x.lai) ** 2))); r2 = float(1 - np.sum((pred - x.lai) ** 2) / np.sum((x.lai - x.lai.mean()) ** 2))
        hi = x.lai > 3; rmse_hi = float(np.sqrt(np.mean((pred[hi.values] - x.lai[hi]) ** 2)))
        out[f"{c}|{form}"] = {"coef_all": list(map(float, f(x.wdrvi, x.lai))), "loyo_rmse": rmse, "loyo_r2": r2, "rmse_LAI_gt3": rmse_hi, "n": int(len(x)), "years": sorted(map(int, x.year.unique()))}
        print(c, form, out[f"{c}|{form}"])
json.dump({"ja": J.to_dict("records"), "calib": out}, open(RES_LAI + "/lai_measured.json", "w"), indent=1, default=float)
