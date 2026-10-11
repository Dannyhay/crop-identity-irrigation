"""Per-year canopy metrics at Ne2 (irrigated) and Ne3 (rainfed) from MOD13Q1 red/NIR (WDRVI, alpha=0.1) and EVI, dated by composite DOY,
quality = pixel_reliability 0/1. Relates the irrigated-minus-rainfed canopy contrast to the per-year midday LE contrast."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, CODE_SURFACE + ""); from r1_common import *
MZ, SY = crop_years("US-Ne2", "US-Ne3", "maize"), crop_years("US-Ne2", "US-Ne3", "soy")
def series(s, mode):
    z = np.load(RES_LAI + f"/cube_{s}.npz"); d = pd.to_datetime(z["dates"]); i, j = json.loads(str(z["towers"]))[s]
    rot = np.load(RES_LAI + f"/rot_{s}.npy")
    if mode == "tower": m = np.zeros((33, 33), bool); m[i, j] = True
    else: m = np.zeros((33, 33), bool); m[i-1:i+2, j-1:j+2] = True; m &= rot > 0.3     # pure field pixels: strong rotation signal
    red, nir, rel, cd, evi = z["red"] * 1e-4, z["nir"] * 1e-4, z["rel"], z["cdoy"], z["evi"] * 1e-4
    ok = np.isin(rel, [0, 1]); w = np.where(ok, (0.1 * nir - red) / (0.1 * nir + red), np.nan); e = np.where(ok, evi, np.nan)
    rows = []
    for k in range(len(d)):
        dd = cd[k][m]; dd = dd[dd > 0]
        if not len(dd): continue
        doy = float(np.median(dd)); yr = d[k].year + (1 if (d[k].dayofyear > 300 and doy < 60) else 0)
        rows.append(dict(year=yr, doy=doy, wdrvi=np.nanmean(w[k][m]), evi=np.nanmean(e[k][m]), npix=int(m.sum())))
    return pd.DataFrame(rows).dropna(subset=["wdrvi"])
def metrics(x):
    o = {}
    for v in ("wdrvi", "evi"):
        ja = x[(x.doy >= 182) & (x.doy <= 243)][v]; sea = x[(x.doy >= 152) & (x.doy <= 273)].sort_values("doy")
        o[f"{v}_JA"] = ja.mean() if len(ja) >= 2 else np.nan; o[f"{v}_peak"] = sea[v].max() if len(sea) else np.nan
        o[f"{v}_int"] = np.trapz(sea[v], sea.doy) / (sea.doy.max() - sea.doy.min()) if len(sea) >= 5 else np.nan
        # green-up: DOY where the season first crosses halfway between spring minimum (DOY 100-160) and peak
        spr = x[(x.doy >= 100) & (x.doy <= 160)][v]
        if len(spr) and len(sea):
            half = (spr.min() + sea[v].max()) / 2; s2 = x[(x.doy >= 120) & (x.doy <= 230)].sort_values("doy")
            above = s2[s2[v] >= half]
            if len(above):
                k = s2.index.get_loc(above.index[0]); 
                if k > 0:
                    a, b = s2.iloc[k - 1], s2.iloc[k]; o[f"{v}_greenup"] = a.doy + (half - a[v]) / (b[v] - a[v]) * (b.doy - a.doy)
    return o
OUT = {}
for mode in ("tower", "pure3x3"):
    T = {s: series(s, mode) for s in ("US-Ne2", "US-Ne3")}
    if mode == "tower":
        pd.concat([T[s].assign(site=s) for s in T]).to_csv(RES_LAI + "/vi_timeseries_tower.csv", index=False)
    M = pd.DataFrame({(s, y): metrics(T[s][T[s].year == y]) for s in T for y in sorted(set(MZ + SY))}).T
    M.index.names = ["site", "year"]; D = (M.loc["US-Ne2"] - M.loc["US-Ne3"]); D["crop"] = ["maize" if y in MZ else "soy" for y in D.index]
    OUT[mode] = {"per_year_irr_minus_rain": D.reset_index().to_dict("records"), "per_site": M.reset_index().to_dict("records"), "npix": {s: int(T[s].npix.iloc[0]) for s in T}}
    print(f"\n==== {mode} (pixels: {OUT[mode]['npix']})"); print(D.round(3).to_string())
# flux: per-year July-August midday LE contrast (matched hours)
d = load(); p = {s: midday(v, months=(7, 8)) for s, v in d.items()}; A, B = matched(p["US-Ne2"], p["US-Ne3"])
le = {}
for c, yrs in (("maize", MZ), ("soy", SY)):
    v, u = annual(A, B, yrs, "LE_F_MDS"); le.update(dict(zip(u, v)))
OUT["dle_JA"] = le
json.dump(OUT, open(RES_LAI + "/canopy_years.json", "w"), indent=1, default=float)
print("\nLE contrast JA:", {k: round(v, 1) for k, v in le.items()})
