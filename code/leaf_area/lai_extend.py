"""Apply crop-specific linear WDRVI->green LAI calibration (fit on 2001-2007 measured LAI) to MODIS tower-pixel series 2001-2024;
July-August mean LAI per year at Ne2/Ne3; does the crop x irrigation interaction in midday LE survive adjustment for the LAI contrast?"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd
M = json.load(open(RES_LAI + "/lai_measured.json")); K = json.load(open(RES_LAI + "/canopy_years.json"))
le = {int(k): v for k, v in K["dle_JA"].items()}; crop = {r["year"]: r["crop"] for r in K["tower"]["per_year_irr_minus_rain"]}
vi = pd.read_csv(RES_LAI + "/vi_timeseries_tower.csv"); vi["crop"] = vi.year.map(crop); vi = vi.dropna(subset=["crop"])
vi["lai"] = [np.polyval(M["calib"][f"{c}|lin"]["coef_all"], w) for c, w in zip(vi.crop, vi.wdrvi)]
meas = pd.DataFrame(M["ja"]).set_index(["site", "Year"]).LAIg_JA
rows = []
for y in sorted(crop):
    r = {"year": y, "crop": crop[y], "dle": le.get(y, np.nan)}
    for s in ("US-Ne2", "US-Ne3"):
        x = vi[(vi.site == s) & (vi.year == y)].sort_values("doy")
        r[s] = float(np.interp(np.arange(182, 244), x.doy, x.lai).mean()) if len(x) > 4 else np.nan
        r[s + "_meas"] = meas.get((s, y), np.nan)
    rows.append(r)
D = pd.DataFrame(rows); D["dlai"] = D["US-Ne2"] - D["US-Ne3"]; D["dlai_meas"] = D["US-Ne2_meas"] - D["US-Ne3_meas"]
print(D.round(2).to_string())
v = D.dropna(subset=["dlai_meas"]); print("\nMODIS-LAI vs measured JA contrast (2002-2007): r = %.2f, bias %+.2f" % (np.corrcoef(v.dlai, v.dlai_meas)[0, 1], (v.dlai - v.dlai_meas).mean()))
x = D.dropna(subset=["dle", "dlai"]).copy(); x["mz"] = (x.crop == "maize").astype(float); rng = np.random.default_rng(3)
def fit(x):
    b0 = np.linalg.lstsq(np.column_stack([np.ones(len(x)), x.mz]), x.dle, rcond=None)[0]
    b1 = np.linalg.lstsq(np.column_stack([np.ones(len(x)), x.mz, x.dlai]), x.dle, rcond=None)[0]
    b2 = np.linalg.lstsq(np.column_stack([np.ones(len(x)), x.mz, x.dlai, x.mz * x.dlai]), x.dle, rcond=None)[0]
    return np.array([x[x.mz == 1].dlai.mean() - x[x.mz == 0].dlai.mean(), b0[1], b1[1], b1[2], x[x.mz == 1].dlai.mean(), x[x.mz == 0].dlai.mean(),
                     np.polyfit(x[x.mz == 1].dlai, x[x.mz == 1].dle, 1)[0], np.polyfit(x[x.mz == 0].dlai, x[x.mz == 0].dle, 1)[0]])
pt = fit(x); bs = np.array([fit(pd.concat([x[x.mz == 1].sample(frac=1, replace=True, random_state=rng.integers(1e9)), x[x.mz == 0].sample(frac=1, replace=True, random_state=rng.integers(1e9))])) for _ in range(4000)])
nm = ["crop diff in dLAI", "crop diff in dLE", "crop diff in dLE | dLAI", "dLE per unit dLAI (common)", "dLAI maize", "dLAI soy", "slope maize", "slope soy"]
R = {}
for k, n in enumerate(nm):
    R[n] = [float(pt[k]), float(np.percentile(bs[:, k], 2.5)), float(np.percentile(bs[:, k], 97.5))]; print("%-28s %+.2f [%+.2f, %+.2f]" % (n, *R[n]))
json.dump({"per_year": D.to_dict("records"), "stats": R, "n_maize": int(x.mz.sum()), "n_soy": int((1 - x.mz).sum())}, open(RES_LAI + "/lai_extended.json", "w"), indent=1, default=float)
