"""R2 additions after the second review: (1) common-support (post-stratified) surface contrast; (2) compound-day sensitivities:
antecedent (previous-day) storage and leave-one-year-out synergy, years per cell; (3) absolute rainfed storage by wetness class and crop;
(4) boundary-layer configuration comparison on common dates with exclusion counts. Writes surface.json['common_support'],
['compound_extra'], ['storage_by_class'] and bl.json['sensitivity_commondate']."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, CODE_SURFACE + "")
from r1_common import *
d = load(); p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}

# ---------------- 1. common meteorological and phenological support ----------------
# day-level contrasts; strata = month x ERA5 Ta tercile x SW tercile (pooled over all crop-matched days); each crop's
# contrast is standardised to the pooled stratum frequencies (direct standardisation); year bootstrap over per-year standardised means
g = pd.DataFrame(dict(date=A.date.values, year=A.index.year, month=A.index.month, ta=A.TA_ERA.values, sw=A.SW_IN_F.values, dle=(A.LE_F_MDS - B.LE_F_MDS).values))
n = g.groupby("date").size(); g = g.groupby(["year", "date"]).mean().reset_index(); g = g[g.date.map(n) >= 3]
g["crop"] = g.year.map({y: c for c in used for y in used[c]}); g = g.dropna(subset=["crop"]); g["month"] = g.month.round().astype(int)
g["ta_t"] = pd.qcut(g.ta, 3, labels=False); g["sw_t"] = pd.qcut(g.sw, 3, labels=False)
g["stratum"] = g.month.astype(str) + "|" + g.ta_t.astype(str) + "|" + g.sw_t.astype(str)
w = g.stratum.value_counts(normalize=True)
def std_contrast(x):
    m = x.groupby("stratum").dle.mean(); ww = w.reindex(m.index); return float((m * ww).sum() / ww.sum())
CS = {}
for c in ("maize", "soy"):
    x = g[g.crop == c]; yrs = sorted(x.year.unique())
    pt = std_contrast(x); bs = []
    for _ in range(2000):
        sel = rng().choice(yrs, len(yrs)); bs.append(std_contrast(pd.concat([x[x.year == y] for y in sel])))
    CS[c] = {"standardised": [pt, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], "unstandardised_daymean": float(x.dle.mean()),
             "strata_covered": int(x.stratum.nunique()), "_bs": bs}
dd = np.array(CS["maize"]["_bs"]) - np.array(CS["soy"]["_bs"])
CS["interaction"] = [CS["maize"]["standardised"][0] - CS["soy"]["standardised"][0], float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5))]
for c in ("maize", "soy"): CS[c].pop("_bs")
CS["n_strata"] = int(g.stratum.nunique()); CS["definition"] = "month x pooled ERA5 Ta tercile x pooled SW tercile; direct standardisation to pooled stratum frequencies"
# overlap of ERA5 Ta and SW distributions between crop years
for v in ("ta", "sw"):
    a_, b_ = g[g.crop == "maize"][v], g[g.crop == "soy"][v]
    CS[f"{v}_quantiles"] = {"maize": [float(a_.quantile(q)) for q in (.05, .5, .95)], "soy": [float(b_.quantile(q)) for q in (.05, .5, .95)]}
jdump("common_support", CS); print("COMMON SUPPORT", json.dumps({k: v for k, v in CS.items() if k != "definition"}, default=float))

# ---------------- 2. compound sensitivities ----------------
from importlib import reload
# rebuild the daily table as in r1_surface_c (de-seasonalised storage), with previous-day storage
dayS = B.groupby("date").Sroot.mean(); ds_ = pd.DataFrame({"s": dayS.values, "doy": dayS.index.dayofyear})
CLIM = ds_.groupby("doy").s.mean().reindex(range(140, 260)).interpolate().rolling(15, center=True, min_periods=1).mean()
s3c = dayS - pd.Series(dayS.index.dayofyear, index=dayS.index).map(CLIM)
DY = pd.DataFrame(dict(date=A.date.values, year=A.index.year, month=A.index.month, ta_era=A.TA_ERA.values, le2=A.LE_F_MDS.values, le3=B.LE_F_MDS.values, h2=A.H_F_MDS.values, h3=B.H_F_MDS.values))
n = DY.groupby("date").size(); DY = DY.groupby(["year", "date"]).mean().reset_index(); DY = DY[DY.date.map(n) >= 3]
DY["crop"] = DY.year.map({y: c for c in used for y in used[c]}); DY = DY.dropna(subset=["crop"]); DY["dle"] = DY.le2 - DY.le3; DY["dh"] = DY.h2 - DY.h3
DY["s3c"] = DY.date.map(s3c); DY["s3c_prev"] = (DY.date - pd.Timedelta(days=1)).map(s3c)
DY = DY[DY.month.round().astype(int).isin([7, 8])].copy()
DY["hot"] = DY.groupby("year").ta_era.transform(lambda v: v >= v.quantile(.8))
def synergy(x, drycol):
    x = x.dropna(subset=[drycol, "dle"]).copy(); x["dry"] = x[drycol] < DY[drycol].median()
    X = np.column_stack([np.ones(len(x)), x.hot.values, x.dry.values, (x.hot & x.dry).values]).astype(float)
    return np.linalg.lstsq(X, x.dle.values, rcond=None)[0][3], x
CE = {}
for c in ("maize", "soy"):
    x = DY[DY.crop == c]
    o = {}
    # antecedent storage
    b_prev, xp = synergy(x, "s3c_prev"); yrs = sorted(xp.year.unique()); bs = []
    for _ in range(2000):
        sel = rng().choice(yrs, len(yrs)); bs.append(synergy(pd.concat([xp[xp.year == y] for y in sel]), "s3c_prev")[0])
    o["synergy_antecedent"] = [float(b_prev), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
    # leave-one-year-out on the same-day definition
    b0, x0 = synergy(x, "s3c"); loyo = [float(synergy(x0[x0.year != y], "s3c")[0]) for y in sorted(x0.year.unique())]
    o["synergy_sameday"] = float(b0); o["synergy_loyo_min"] = min(loyo); o["synergy_loyo_max"] = max(loyo)
    # years and distinct heat episodes per cell (episode = run of consecutive hot days)
    x0["dry"] = x0.s3c < DY.s3c.median(); cells = {}
    for k, (h_, d_) in {"cool_wet": (False, False), "cool_dry": (False, True), "hot_wet": (True, False), "hot_dry": (True, True)}.items():
        cc = x0[(x0.hot == h_) & (x0.dry == d_)].sort_values("date")
        ep = int(((cc.date.diff() != pd.Timedelta(days=1)) | cc.date.diff().isna()).sum()) if len(cc) else 0
        cells[k] = {"n_days": int(len(cc)), "n_years": int(cc.year.nunique()), "n_episodes": ep, "max_share_one_year": float(cc.year.value_counts(normalize=True).max()) if len(cc) else np.nan}
    o["cells"] = cells
    CE[c] = o
    print("COMPOUND EXTRA", c, json.dumps(o, default=float))
jdump("compound_extra", CE)

# ---------------- 3. absolute rainfed storage by wetness class and crop ----------------
q = DY.s3c.quantile([1 / 3, 2 / 3]).values; DY["cls"] = np.digitize(DY.s3c, q)
DY["s3"] = DY.date.map(dayS); DY["s2"] = DY.date.map(A.groupby("date").Sroot.mean())
SB = {}
for c in ("maize", "soy"):
    for t, nm in ((0, "driest"), (1, "middle"), (2, "wettest")):
        x = DY[(DY.crop == c) & (DY.cls == t)]
        SB[f"{c}|{nm}"] = {"rainfed_storage_mm": [float(x.s3.quantile(.05)), float(x.s3.median()), float(x.s3.quantile(.95))],
                           "irrigated_storage_mm": [float(x.s2.quantile(.05)), float(x.s2.median()), float(x.s2.quantile(.95))],
                           "n_days": int(len(x)), "n_years": int(x.year.nunique()), "frac_august": float((x.month.round() == 8).mean())}
jdump("storage_by_class", SB)
for k, v in SB.items(): print("STORAGE", k, v)

# ---------------- 4. boundary layer: configuration comparison on common dates ----------------
W = WORK + ""; D = pd.read_csv(f"{W}/r1_campaign.csv")
phys = np.ones(len(D), bool)
for s_ in ("Ne2", "Ne3"):
    for t_ in ("", "14"): phys &= D[f"theta{t_}_{s_}"].between(280, 330) & D[f"h{t_}_{s_}"].between(50, 5000) & D[f"q{t_}_{s_}"].between(0.5, 40)
    if f"ac_max_{s_}" in D: phys &= ~(D[f"ac_max_{s_}"] > 0.9)
EXC = D[~phys].groupby(["config", "crop"]).size().unstack(fill_value=0).to_dict("index")
D = D[phys].copy()
for v in ("h", "q", "theta", "margin"): D[f"d{v}"] = D[f"{v}_Ne2"] - D[f"{v}_Ne3"]
for col in ("cross_Ne2", "cross_Ne3"): D[col] = D[col].astype(bool)
b0 = D[D.config == "ri031"].set_index("date"); CD = {"excluded_by_config_and_crop": EXC}
def net(x): return 100 * ((x.cross_Ne2 & ~x.cross_Ne3).sum() - (~x.cross_Ne2 & x.cross_Ne3).sum()) / len(x)
for cv in ("ri024", "ri039", "beta01", "beta03", "divU5", "cu", "closure", "noise1", "noise2", "noise3"):
    g1 = D[D.config == cv].set_index("date"); ix = g1.index.intersection(b0.index); g1 = g1.loc[ix]; g0 = b0.loc[ix]
    o = {"n_days": int(len(ix))}
    for crop in ("maize", "soy"):
        m1, m0 = g1[g1.crop == crop], g0[g0.crop == crop]
        o[crop] = {v: [float(m1[f"d{v}"].mean()), float(m0[f"d{v}"].mean())] for v in ("h", "q", "theta", "margin")}
        o[crop]["net_cross"] = [float(net(m1)), float(net(m0))]; o[crop]["n_days"] = int(len(m1))
    o["crop_difference"] = {v: [o["maize"][v][0] - o["soy"][v][0], o["maize"][v][1] - o["soy"][v][1]] for v in ("h", "q", "theta", "margin", "net_cross")}
    CD[cv] = o
bl = json.load(open(f"{R}/bl.json")); bl["sensitivity_commondate"] = CD; json.dump(bl, open(f"{R}/bl.json", "w"), indent=1, default=float)
for cv, o in CD.items():
    if cv == "excluded_by_config_and_crop": continue
    print("COMMONDATE %-8s n=%d  maize dh %+.0f (primary %+.0f) dq %+.2f (%+.2f) margin %+.0f (%+.0f) net %+.1f (%+.1f) | cropdiff dh %+.0f (%+.0f)" % (
        cv, o["n_days"], *o["maize"]["h"], *o["maize"]["q"], *o["maize"]["margin"], *o["maize"]["net_cross"], *o["crop_difference"]["h"]))
print("EXCLUDED", EXC)
