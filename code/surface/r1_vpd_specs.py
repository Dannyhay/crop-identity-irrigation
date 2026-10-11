"""Specification sensitivity of the demand response (review point 5): soybean-minus-maize difference in the
physical-unit LE-VPD slope under alternative windows, screens, covariates, forcing series and a pooled model
with an explicit crop x VPD interaction. Year-cluster bootstrap throughout. Writes surface.json['vpd_specs']."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np, pandas as pd
from r1_common import *

d = load(); p = {s: midday(v) for s, v in d.items()}
NB = 1000


def wetdays(df, thr=2.0):
    r = df.groupby("date").P_ERA.sum(); w = r[r > thr].index
    return set(w) | set(w + pd.Timedelta(days=1))


def ols(X, y):
    return np.linalg.lstsq(X, y, rcond=None)[0]


def design(g, vcol, cov):
    return np.column_stack([np.ones(len(g)), g[vcol].values] + [g[c].values for c in cov])


def sep_diff(x, vcol, cov):
    """separate fits by crop; returns soy-minus-maize slope, CI, bootstrap fraction < 0, and per-crop slopes"""
    out, bs = {}, {}
    for c in ("maize", "soy"):
        g = x[x.crop == c]; yrs = g.year.unique(); grp = {y: g[g.year == y] for y in yrs}
        b0 = ols(design(g, vcol, cov), g.LE_F_MDS.values)[1]; bb = []
        for _ in range(NB):
            gg = pd.concat([grp[y] for y in rng().choice(yrs, len(yrs))]); bb.append(ols(design(gg, vcol, cov), gg.LE_F_MDS.values)[1])
        out[c] = float(b0); bs[c] = np.array(bb); out[f"n_years_{c}"] = int(len(yrs)); out[f"n_hours_{c}"] = int(len(g))
    dd = bs["soy"] - bs["maize"]
    out["diff"] = [out["soy"] - out["maize"], float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5)), float((dd < 0).mean())]
    return out


def pooled(x, vcol, cov):
    """one model: crop intercept, VPD, crop x VPD, common covariate slopes; coefficient on soy x VPD"""
    def fit(g):
        s_ = (g.crop == "soy").astype(float).values
        X = np.column_stack([np.ones(len(g)), s_, g[vcol].values, s_ * g[vcol].values] + [g[c].values for c in cov])
        return ols(X, g.LE_F_MDS.values)[3]
    yrs = x.year.unique(); grp = {y: x[x.year == y] for y in yrs}
    b0 = fit(x); bb = np.array([fit(pd.concat([grp[y] for y in rng().choice(yrs, len(yrs))])) for _ in range(NB)])
    return {"diff": [float(b0), float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5)), float((bb < 0).mean())]}


SPECS = [  # name, months, dry-days only, sw threshold, vpd column, covariates, pooled?
    ("primary", (7, 8), True, 600, "VPD_F", ["SW_IN_F", "Sroot"], False),
    ("pooled_interaction", (7, 8), True, 600, "VPD_F", ["SW_IN_F", "Sroot"], True),
    ("june_august", (6, 7, 8), True, 600, "VPD_F", ["SW_IN_F", "Sroot"], False),
    ("all_days", (7, 8), False, 600, "VPD_F", ["SW_IN_F", "Sroot"], False),
    ("swc10_covariate", (7, 8), True, 600, "VPD_F", ["SW_IN_F", "SWC_F_MDS_1"], False),
    ("era5_vpd", (7, 8), True, 600, "VPD_ERA", ["SW_IN_F", "Sroot"], False),
    ("sw_only", (7, 8), True, 600, "VPD_F", ["SW_IN_F"], False),
    ("documented_labels", (7, 8), True, 600, "VPD_F", ["SW_IN_F", "Sroot"], False),
]
OUT = {}
for s in ("US-Ne2", "US-Ne3"):
    wd = wetdays(d[s]); base = p[s].reset_index()
    base["crop"] = [croplab(s, y)[0] for y in base.year]
    for name, months, dry, sw, vcol, cov, pool in SPECS:
        x = base[base.month.isin(months) & (base.SW_IN_F >= sw)]
        if name == "documented_labels": x = x[[croplab(s, y)[1] == "documented" for y in x.year]]
        if dry: x = x[~x.date.isin(wd)]
        x = x.dropna(subset=["LE_F_MDS", vcol, "crop"] + cov)
        lo = max(x[x.crop == c][vcol].quantile(.05) for c in ("maize", "soy"))
        hi = min(x[x.crop == c][vcol].quantile(.95) for c in ("maize", "soy"))
        x = x[x[vcol].between(lo, hi)]
        res = pooled(x, vcol, cov) if pool else sep_diff(x, vcol, cov)
        res["support"] = [float(lo), float(hi)]
        OUT[f"{s}|{name}"] = res
        print("%-7s %-20s soy-maize %+.2f [%+.2f, %+.2f] P<0 %.3f" % (s, name, *res["diff"]))
jdump("vpd_specs", OUT)
