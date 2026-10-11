"""Why the wetness classes are de-seasonalised (Methods 2.4) and why storage is not a node in the daily networks (Supplementary S1).
(1) With the within-summer storage anomaly, wet days are mostly June and dry days mostly August;
(2) after removing the day-of-year climatology, the July-August anomaly is nearly uncorrelated with day of year;
(3) daily rainfed root-zone storage is close to a random walk (lag-1 autocorrelation per July-August site-year, detrended as in the networks).
Writes surface.json['phenology_check']."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np, pandas as pd
from r1_common import *

d = load()
p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
yrs = used["maize"] + used["soy"]; crop = {y: c for c in used for y in used[c]}

# daily midday rainfed storage on matched days with at least 3 matched hours (as in r1_surface_b/c)
g = pd.DataFrame(dict(date=B.date.values, year=B.index.year, s3=B.Sroot.values))
n = g.groupby("date").size(); g = g.groupby(["year", "date"]).mean().reset_index(); g = g[g.date.map(n) >= 3]
g = g[g.year.isin(yrs)].copy(); g["month"] = g.date.dt.month; g["doy"] = g.date.dt.dayofyear; g["crop"] = g.year.map(crop)

# (1) within-summer anomaly, pooled terciles (the definition the de-seasonalised classes replace)
g["anom"] = g.s3 - g.groupby("year").s3.transform("mean")
q = g.anom.quantile([1 / 3, 2 / 3]).values; t = np.digitize(g.anom, q)
out = {"within_summer_tercile_wet_frac_june": float((g.month[t == 2] == 6).mean()),
       "within_summer_tercile_dry_frac_august": float((g.month[t == 0] == 8).mean())}

# (2) de-seasonalised anomaly (day-of-year climatology, all years, 15-day smoothing) vs day of year, July-August
dayS = B.groupby("date").Sroot.mean(); ds_ = pd.DataFrame({"s": dayS.values, "doy": dayS.index.dayofyear})
CLIM = ds_.groupby("doy").s.mean().reindex(range(140, 260)).interpolate().rolling(15, center=True, min_periods=1).mean()
g["s3c"] = g.s3 - g.doy.map(CLIM); ja = g[g.month.isin([7, 8])]
out["deseasonalised_JA_r_anom_doy"] = {c: float(ja[ja.crop == c][["s3c", "doy"]].corr().iloc[0, 1]) for c in ("maize", "soy")}

# (3) lag-1 autocorrelation of daily rainfed storage as the July-August networks see it (Supplementary S1): daily means of
#     the midday hours (11-15 LST, SW_IN > 50 W m-2) at US-Ne3, linearly detrended within each crop-matched site-year
x = d["US-Ne3"]; x = x[x.month.isin([7, 8]) & x.hour.between(11, 15) & (x.SW_IN_F > 50)]
sd = x.groupby(x.time.dt.normalize()).Sroot.mean()
ac = []
for y in yrs:
    v = sd[sd.index.year == y].dropna(); t = np.arange(len(v)); b = np.polyfit(t, v.values, 1)
    ac.append(pd.Series(v.values - np.polyval(b, t), index=v.index).autocorr(1))
ac = np.array(ac)
out["rainfed_storage_lag1_autocorr_JA_siteyears"] = {"definition": "daily midday means, July-August, US-Ne3, linearly detrended per site-year",
    "min": float(np.nanmin(ac)), "median": float(np.nanmedian(ac)), "max": float(np.nanmax(ac)), "n": int(np.isfinite(ac).sum())}
jdump("phenology_check", out)
print(out)
