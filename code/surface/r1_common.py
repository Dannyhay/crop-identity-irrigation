"""Shared definitions for the R1 surface analyses. Every quantity in the paper is derived here once."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "surface"))
from crop_table import croplab  # documentary manifest (R1)

W = os.environ.get("MEAD_WORK", WORK + "")
R = os.environ.get("MEAD_RESULTS", RESULTS + "")
S = ["US-Ne1", "US-Ne2", "US-Ne3"]
YEARS = list(range(2001, 2025))
NBOOT = 5000
# soil layers represented by each probe (cm): 10 -> 0-17.5, 25 -> 17.5-37.5, 50 -> 37.5-75, 100 -> 75-125
DZ = {"SWC_F_MDS_1": 17.5, "SWC_F_MDS_2": 20.0, "SWC_F_MDS_3": 37.5, "SWC_F_MDS_4": 50.0}
KB1, KAPPA = 1.89, 0.41          # excess resistance for heat, kB^-1 / kappa = 4.61 (Thom, 1972)


def derive(df):
    x = df.copy(); T = x.TA_F; P = x.PA_F
    x["vpd_kpa"] = x.VPD_F / 10.
    es = 0.6108 * np.exp(17.27 * T / (T + 237.3))
    x["s"] = 4098 * es / (T + 237.3) ** 2; x["gam"] = 0.000665 * P
    x["rho"] = P * 1000 / (287.05 * (T + 273.15))
    x["A"] = x.LE_F_MDS + x.H_F_MDS                       # turbulent sum used as available energy
    x["EF"] = x.LE_F_MDS / x.A
    x.loc[(x.A < 50) | (x.EF < 0) | (x.EF > 1.5), "EF"] = np.nan
    ust = x.USTAR.where(x.USTAR > 0.05)
    x["ra"] = x.WS_F / ust ** 2 + (KB1 / KAPPA) / ust
    x["rs"] = (x.ra / x.gam) * ((x.s * x.A + x.rho * 1005 * x.vpd_kpa / x.ra) / x.LE_F_MDS - x.s - x.gam)
    x.loc[(x.LE_F_MDS < 30) | (x.rs <= 0) | (x.rs > 2000), "rs"] = np.nan
    x["gs"] = 1000 / x.rs                                   # bulk surface conductance, mm s-1
    x["omega"] = (x.s / x.gam + 1) / (x.s / x.gam + 1 + x.rs / x.ra)
    x["WUE"] = 44.1 * x.GPP_NT_VUT_REF / x.LE_F_MDS
    x.loc[(x.LE_F_MDS < 30) | (x.GPP_NT_VUT_REF < 0), "WUE"] = np.nan
    x["NEE_meas"] = x.NEE_VUT_REF.where(x.NEE_VUT_REF_QC == 0)
    x["Sroot"] = sum(x[c] * dz for c, dz in DZ.items()) / 10.   # 0-125 cm storage, mm
    x["closure"] = x.A / x.NETRAD
    x["date"] = x.time.dt.normalize()
    return x


def load():
    return {s: derive(pd.read_pickle(f"{W}/{s}.pkl")) for s in S}


def midday(df, h=(11, 15), months=(6, 7, 8)):
    m = (df.month.isin(months)) & (df.hour.between(*h)) & (df.SW_IN_F > 50)
    x = df[m]
    return x[(x.LE_F_MDS_QC == 0) & (x.H_F_MDS_QC == 0)].set_index("time")


def matched(a, b):
    ix = a.index.intersection(b.index)
    return a.loc[ix], b.loc[ix]


_rng = np.random.default_rng(20261005)


def rng():
    return _rng


def boot(v, n=NBOOT):
    v = np.asarray(v, float); v = v[~np.isnan(v)]
    if len(v) < 3: return [float(np.mean(v)) if len(v) else np.nan, np.nan, np.nan]
    b = _rng.choice(v, (n, len(v))).mean(1)
    return [float(v.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


def boot_diff(a, b, n=NBOOT):
    """difference of means of two independent sets of annual values; returns m, lo, hi, fraction>0"""
    a = np.asarray(a, float); a = a[~np.isnan(a)]; b = np.asarray(b, float); b = b[~np.isnan(b)]
    if len(a) < 3 or len(b) < 3: return [np.nan] * 4
    d = _rng.choice(a, (n, len(a))).mean(1) - _rng.choice(b, (n, len(b))).mean(1)
    return [float(a.mean() - b.mean()), float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5)), float((d > 0).mean())]


def crop_years(A, B, crop, tier="all"):
    out = []
    for y in YEARS:
        cA, sA, oA = croplab(A, y); cB, sB, oB = croplab(B, y)
        if cA != crop or cB != crop: continue
        if tier == "documented" and not (sA == "documented" and sB == "documented"): continue
        if tier == "confident" and not (oA and oB): continue
        out.append(y)
    return out


ROBUST = {"gs", "omega"}          # inverted quantities: per-year medians (inversion unstable on wet surfaces)
def annual(a, b, years, var, minh=100):
    vals, used = [], []
    agg = "median" if var in ROBUST else "mean"
    for y in years:
        sa, sb = a[a.index.year == y], b[b.index.year == y]
        if len(sa) < minh: continue
        vals.append(float(getattr(sa[var], agg)() - getattr(sb[var], agg)())); used.append(y)
    return np.array(vals), used


def jdump(key, obj):
    os.makedirs(R, exist_ok=True); f = f"{R}/surface.json"
    d = json.load(open(f)) if os.path.exists(f) else {}
    d[key] = obj; json.dump(d, open(f, "w"), indent=1, default=float)
