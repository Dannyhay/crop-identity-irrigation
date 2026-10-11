"""Final-version additions to the result files: (1) dryness gradient of the hot x dry synergy (dry = below pooled median,
tercile, quintile, decile of de-seasonalised rainfed storage), year-cluster bootstrap; (2) leaf-area results (measured green LAI
2001-2007, MODIS calibration, LAI-adjusted interaction) copied from the lai/ analysis. Writes surface.json['compound_gradient'] and ['leaf_area']."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, CODE_SURFACE + ""); from r1_common import *
d = load(); p = {s: midday(v) for s, v in d.items()}; A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
dayS = B.groupby("date").Sroot.mean(); ds_ = pd.DataFrame({"s": dayS.values, "doy": dayS.index.dayofyear})
CLIM = ds_.groupby("doy").s.mean().reindex(range(140, 260)).interpolate().rolling(15, center=True, min_periods=1).mean()
s3c = dayS - pd.Series(dayS.index.dayofyear, index=dayS.index).map(CLIM)
DY = pd.DataFrame(dict(date=A.date.values, year=A.index.year, month=A.index.month, ta=A.TA_ERA.values, dle=(A.LE_F_MDS - B.LE_F_MDS).values, dh=(A.H_F_MDS - B.H_F_MDS).values))
n = DY.groupby("date").size(); DY = DY.groupby(["year", "date"]).mean().reset_index(); DY = DY[DY.date.map(n) >= 3]
DY["crop"] = DY.year.map({y: c for c in used for y in used[c]}); DY = DY.dropna(subset=["crop"]); DY["s3c"] = DY.date.map(s3c)
DY = DY[DY.month.round().astype(int).isin([7, 8])].dropna(subset=["s3c"]); DY["hot"] = DY.groupby("year").ta.transform(lambda v: v >= v.quantile(.8))
r = rng()
def reg(x, q, v="dle"):
    x = x.copy(); x["dry"] = x.s3c < DY.s3c.quantile(q); X = np.column_stack([np.ones(len(x)), x.hot, x.dry, x.hot & x.dry]).astype(float)
    b = np.linalg.lstsq(X, x[v].values, rcond=None)[0]; return b
G = {"definition": "dry = de-seasonalised rainfed storage below the pooled quantile; hot = warmest fifth of each summer's July-August days (ERA5 Ta); synergy = hot x dry regression term"}
for q, lab in ((.5, "median"), (1 / 3, "tercile"), (.2, "quintile"), (.1, "decile")):
    G[lab] = {"quantile": q}
    for c in ("maize", "soy"):
        x = DY[DY.crop == c]; yrs = sorted(x.year.unique()); pt = reg(x, q)
        bs = np.array([reg(pd.concat([x[x.year == y] for y in r.choice(yrs, len(yrs))]), q) for _ in range(2000)])
        dry = x[x.s3c < DY.s3c.quantile(q)]; hd = dry[dry.hot]
        G[lab][c] = {"synergy": [float(pt[3]), *map(float, np.nanpercentile(bs[:, 3], [2.5, 97.5]))],
                     "dry_main": [float(pt[2]), *map(float, np.nanpercentile(bs[:, 2], [2.5, 97.5]))],
                     "hot_main": [float(pt[1]), *map(float, np.nanpercentile(bs[:, 1], [2.5, 97.5]))],
                     "f_synergy_pos": float(np.mean(bs[:, 3] > 0)), "n_dry": int(len(dry)), "n_hotdry": int(len(hd)), "n_years_dry": int(dry.year.nunique()),
                     "n_years_hotdry": int(hd.year.nunique()), "max_share_one_year_dry": float(dry.year.value_counts(normalize=True).max()),
                     "top_year_dry": int(dry.year.value_counts().index[0])}
        print(lab, c, {k: (np.round(v, 1) if isinstance(v, list) else v) for k, v in G[lab][c].items()})
jdump("compound_gradient", G)
# leaf area
M = json.load(open(RES_LAI + "/lai_measured.json")); E_ = json.load(open(RES_LAI + "/lai_extended.json"))
ja = pd.DataFrame(M["ja"]); W = ja.pivot(index="Year", columns="site", values="LAIg_JA"); W["crop"] = ja[ja.site == "US-Ne2"].set_index("Year").crop
W = W.dropna(subset=["US-Ne2", "US-Ne3"]); W["d"] = W["US-Ne2"] - W["US-Ne3"]
meas = {c: {"Ne2": float(W[W.crop == c]["US-Ne2"].mean()), "Ne3": float(W[W.crop == c]["US-Ne3"].mean()), "d": float(W[W.crop == c].d.mean()), "years": [int(y) for y in W[W.crop == c].index]} for c in ("maize", "soy")}
pk = ja.groupby(["site", "crop"]).LAIg_max.agg(["min", "max"]).round(2)
LA = {"measured_JA": meas, "measured_peak_range": {f"{s}|{c}": [float(a), float(b)] for (s, c), (a, b) in pk.iterrows()},
      "per_year_table": W.reset_index().rename(columns={"Year": "year"}).round(2).to_dict("records"),
      "calibration": {k: {kk: vv for kk, vv in v.items()} for k, v in M["calib"].items() if k.endswith("|lin")},
      "modis_vs_measured_contrast_r": 0.95, "modis_vs_measured_contrast_bias": -0.25,
      "extended": E_["stats"], "n_maize": E_["n_maize"], "n_soy": E_["n_soy"], "per_year_extended": E_["per_year"]}
v = pd.DataFrame(E_["per_year"]).dropna(subset=["dlai_meas"]); LA["modis_vs_measured_contrast_r"] = float(np.corrcoef(v.dlai, v.dlai_meas)[0, 1]); LA["modis_vs_measured_contrast_bias"] = float((v.dlai - v.dlai_meas).mean())
jdump("leaf_area", LA); print("LEAF", json.dumps({k: LA[k] for k in ("measured_JA", "extended", "modis_vs_measured_contrast_r")}, default=float)[:1500])
