"""R1 surface analyses, part C (post-R1 additions, October 2026).
1. Crop difference per field: (maize - soybean) at US-Ne2 and at US-Ne3, whose difference is the interaction.
2. GPP per unit bulk conductance (canopy-scale intrinsic water-use efficiency, umol CO2 per mol H2O
   conductance): a leaf-area-cancelling indicator of leaf-level physiology, by crop and treatment, all days
   and by rainfed-wetness tercile.
3. Compound hot x dry conditioning of the irrigated-rainfed contrast: ERA5 hot days crossed with the
   rainfed-field root-zone wetness, additivity test, by crop.
Writes surface.json['crop_by_field'], ['gpp_per_gc'], ['compound']."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd
from r1_common import *

d = load()
p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
T1 = json.load(open(f"{R}/surface.json"))["table1"]


def ci(v):  # bootstrap summary as dict
    m, lo, hi = boot(v); return {"mean": m, "lo": lo, "hi": hi, "n": int(np.sum(~np.isnan(np.asarray(v, float))))}


# ============ 1. crop difference per field ============
VARS = {"LE": "LE_F_MDS", "H": "H_F_MDS", "EF": "EF", "Rn": "NETRAD", "gs": "gs", "GPP_NT": "GPP_NT_VUT_REF", "NEE": "NEE_meas",
        "Sroot": "Sroot", "VPD": "VPD_F", "Ta": "TA_F"}
CF = {}
for k, col in VARS.items():
    agg = "median" if col in ROBUST else "mean"
    fm = {}
    for s, df in (("US-Ne2", A), ("US-Ne3", B)):
        per = {c: np.array([getattr(df[df.index.year == y][col], agg)() for y in used[c]]) for c in ("maize", "soy")}
        fm[s] = {"maize_level": boot(per["maize"]), "soy_level": boot(per["soy"]), "maize_minus_soy": boot_diff(per["maize"], per["soy"])}
    # identity: (maize-soy)Ne2 - (maize-soy)Ne3 == interaction of Table 1 (same per-year means)
    cd2 = fm["US-Ne2"]["maize_minus_soy"][0]; cd3 = fm["US-Ne3"]["maize_minus_soy"][0]
    CF[k] = {"US-Ne2": fm["US-Ne2"], "US-Ne3": fm["US-Ne3"], "difference_of_crop_differences": cd2 - cd3,
             "table1_interaction": T1[k]["interaction"][0] if k in T1 else None}
    # uncertainty of the difference of crop differences by the paired route (same as Table 1 interaction)
    CF[k]["difference_ci"] = T1[k]["interaction"] if k in T1 else None
    print("CROPDIFF %-7s Ne2 (irr) maize-soy %+8.2f [%+.2f,%+.2f]  Ne3 (rain) %+8.2f [%+.2f,%+.2f]  diff %+.2f (Table1 int %s)" % (
        k, *fm["US-Ne2"]["maize_minus_soy"][:3], *fm["US-Ne3"]["maize_minus_soy"][:3], cd2 - cd3,
        "%+.2f" % T1[k]["interaction"][0] if k in T1 else "n/a"))
# amplification ratio of the crop difference by irrigation (LE), with bootstrap over years of both sets
mzA = np.array([A[A.index.year == y].LE_F_MDS.mean() for y in used["maize"]]); syA = np.array([A[A.index.year == y].LE_F_MDS.mean() for y in used["soy"]])
mzB = np.array([B[B.index.year == y].LE_F_MDS.mean() for y in used["maize"]]); syB = np.array([B[B.index.year == y].LE_F_MDS.mean() for y in used["soy"]])
rat = []
for _ in range(NBOOT):
    i = rng().integers(0, len(mzA), len(mzA)); j = rng().integers(0, len(syA), len(syA))
    rat.append((mzA[i].mean() - syA[j].mean()) / (mzB[i].mean() - syB[j].mean()))
rat = np.array(rat)
CF["LE_amplification_ratio"] = {"point": float((mzA.mean() - syA.mean()) / (mzB.mean() - syB.mean())),
                                "lo": float(np.percentile(rat, 2.5)), "hi": float(np.percentile(rat, 97.5)), "frac_gt1": float((rat > 1).mean())}
print("AMPLIFICATION irrigated/rainfed crop difference in LE: %.2f [%.2f, %.2f], P(>1)=%.3f" % (
    CF["LE_amplification_ratio"]["point"], CF["LE_amplification_ratio"]["lo"], CF["LE_amplification_ratio"]["hi"], CF["LE_amplification_ratio"]["frac_gt1"]))
# the same at US-Ne1 vs US-Ne3 is not possible (two soybean years at Ne1); report Ne1 maize level for context
jdump("crop_by_field", CF)

# ============ 2. GPP per unit conductance ============
def add_iwue(x):
    x = x.copy()
    gmol = x.gs / 1000. * (x.PA_F * 1000.) / (8.314 * (x.TA_F + 273.15))      # mm s-1 -> mol m-2 s-1
    x["gs_mol"] = gmol
    x["iwue_nt"] = (x.GPP_NT_VUT_REF / gmol).where((x.GPP_NT_VUT_REF > 0) & gmol.notna())
    x["iwue_dt"] = (x.GPP_DT_VUT_REF / gmol).where((x.GPP_DT_VUT_REF > 0) & gmol.notna())
    x["nee_per_g"] = (-x.NEE_meas / gmol).where((x.NEE_meas < 0) & gmol.notna())
    x["wue_le"] = x.WUE
    return x
A2, B2 = add_iwue(A), add_iwue(B)
IW = {}
for v in ("iwue_nt", "iwue_dt", "nee_per_g", "gs", "GPP_NT_VUT_REF", "wue_le"):
    o = {}
    per = {}
    for c in ("maize", "soy"):
        pa = np.array([A2[A2.index.year == y][v].median() for y in used[c]]); pb = np.array([B2[B2.index.year == y][v].median() for y in used[c]])
        per[c] = pa - pb
        o[c] = {"irrigated": boot(pa), "rainfed": boot(pb), "irr_minus_rain": boot(pa - pb),
                "irr_over_rain": float(np.nanmean(pa) / np.nanmean(pb))}
    o["interaction"] = boot_diff(per["maize"], per["soy"])
    IW[v] = o
    print("IWUE %-14s maize irr %7.2f rain %7.2f d %+7.2f [%+.2f,%+.2f] | soy irr %7.2f rain %7.2f d %+7.2f [%+.2f,%+.2f] | int %+.2f [%+.2f,%+.2f]" % (
        v, o["maize"]["irrigated"][0], o["maize"]["rainfed"][0], *o["maize"]["irr_minus_rain"], o["soy"]["irrigated"][0], o["soy"]["rainfed"][0],
        *o["soy"]["irr_minus_rain"], *o["interaction"][:3]))
# crop difference at each field (physiology of maize vs soybean under the same treatment)
for v in ("iwue_nt",):
    for s, df in (("US-Ne2", A2), ("US-Ne3", B2)):
        pm_ = np.array([df[df.index.year == y][v].median() for y in used["maize"]]); ps_ = np.array([df[df.index.year == y][v].median() for y in used["soy"]])
        IW[v][f"{s}_maize_minus_soy"] = boot_diff(pm_, ps_)
        print("IWUE crop diff at %s: %+.1f [%+.1f,%+.1f]" % (s, *IW[v][f"{s}_maize_minus_soy"][:3]))
# by rainfed-wetness class. The within-year storage anomaly used in part B is confounded with phenology
# (wet days are mostly June, dry days mostly August), so here dryness is the rainfed root-zone storage minus its
# day-of-year climatology (all years, 15-day smoothing), restricted to July-August (mature canopy, irrigation under way).
dayS = B.groupby("date").Sroot.mean()
ds_ = pd.DataFrame({"s": dayS.values, "doy": dayS.index.dayofyear})
CLIM = ds_.groupby("doy").s.mean().reindex(range(140, 260)).interpolate().rolling(15, center=True, min_periods=1).mean()
def deseason(dates):
    return pd.Series(dates).map(dayS).values - pd.Series(dates).dt.dayofyear.map(CLIM).values
A2["s3c"] = deseason(A2.date); B2["s3c"] = deseason(B2.date)
ja = A2.index.month.isin([7, 8])
q = pd.Series(A2.s3c[ja & A2.index.year.isin(used["maize"] + used["soy"])]).drop_duplicates().quantile([1 / 3, 2 / 3]).values
IW["by_wetness_class"] = {"definition": "Jul-Aug, rainfed 0-125 cm storage minus day-of-year climatology, pooled terciles", "tercile_bounds_mm": q.tolist()}
for t, nm in ((0, "driest"), (1, "middle"), (2, "wettest")):
    sel = ja & (np.digitize(A2.s3c, q) == t)
    o = {}
    for v in ("iwue_nt", "gs", "GPP_NT_VUT_REF"):
        per = {}
        for c in ("maize", "soy"):
            pa = np.array([A2[sel & (A2.index.year == y)][v].median() for y in used[c]])
            pb = np.array([B2[sel & (B2.index.year == y)][v].median() for y in used[c]])
            per[c] = pa - pb
            o[f"{v}|{c}"] = {"irrigated": boot(pa), "rainfed": boot(pb), "irr_minus_rain": boot(pa - pb),
                             "n_hours": int(A2[sel & A2.index.year.isin(used[c])][v].notna().sum())}
        o[f"{v}|interaction"] = boot_diff(per["maize"], per["soy"])
    IW["by_wetness_class"][nm] = o
    print("WETCLASS %-7s iWUE maize d %+6.1f [%+.1f,%+.1f] soy d %+6.1f [%+.1f,%+.1f] | gs maize d %+5.2f [%+.2f,%+.2f] soy d %+5.2f [%+.2f,%+.2f] | hours m%d s%d" % (
        nm, *o["iwue_nt|maize"]["irr_minus_rain"], *o["iwue_nt|soy"]["irr_minus_rain"], *o["gs|maize"]["irr_minus_rain"], *o["gs|soy"]["irr_minus_rain"],
        o["iwue_nt|maize"]["n_hours"], o["iwue_nt|soy"]["n_hours"]))
# sanity: ratio of means route (GPP contrast / gs contrast) vs median-of-ratios; and sample sizes
IW["hours_with_iwue"] = {"irrigated": int(A2.iwue_nt.notna().sum()), "rainfed": int(B2.iwue_nt.notna().sum())}
jdump("gpp_per_gc", IW)

# ============ 3. compound hot x dry ============
def daily(a, b):
    g = pd.DataFrame(dict(date=a.date.values, year=a.index.year, ta_era=a.TA_ERA.values, vpd_era=a.VPD_ERA.values,
                          le2=a.LE_F_MDS.values, le3=b.LE_F_MDS.values, h2=a.H_F_MDS.values, h3=b.H_F_MDS.values,
                          a2=a.A.values, a3=b.A.values, ta2=a.TA_F.values, ta3=b.TA_F.values, s3=b.Sroot.values, s2=a.Sroot.values,
                          gpp2=a.GPP_NT_VUT_REF.values, gpp3=b.GPP_NT_VUT_REF.values, sw=a.SW_IN_F.values))
    n = g.groupby("date").size(); g = g.groupby(["year", "date"]).mean().reset_index(); g = g[g.date.map(n) >= 3]
    g["ef2"] = g.le2 / g.a2; g["ef3"] = g.le3 / g.a3
    g["dle"] = g.le2 - g.le3; g["dh"] = g.h2 - g.h3; g["def"] = g.ef2 - g.ef3; g["dta"] = g.ta3 - g.ta2; g["dgpp"] = g.gpp2 - g.gpp3
    g["month"] = g.date.dt.month; g["doy"] = g.date.dt.dayofyear
    g["s3c"] = g.s3 - g.doy.map(CLIM)
    return g
DY = daily(A, B)
DY["crop"] = DY.year.map({y: c for c in used for y in used[c]}); DY = DY.dropna(subset=["crop"])
CELLS = ("hot_dry", "hot_wet", "cool_dry", "cool_wet")


def year_weights(yrs, nb=2000):
    return rng().multinomial(len(yrs), np.ones(len(yrs)) / len(yrs), size=nb).astype(float)   # (nb, nyears) year-cluster bootstrap


def cell_boot(g, v, nb=2000):
    """cell means with a year-cluster bootstrap: per-year sums and counts per cell, recombined under resampled years"""
    yrs = np.sort(g.year.unique()); W = year_weights(yrs, nb)
    pt, ci_ = {}, {}
    S = np.zeros((len(CELLS), len(yrs))); N = np.zeros_like(S)
    for i, k in enumerate(CELLS):
        gg = g[(g.hot == k.startswith("hot")) & (g.dry == k.endswith("dry"))].dropna(subset=[v])
        s = gg.groupby("year")[v].sum().reindex(yrs).fillna(0).values; n = gg.groupby("year")[v].size().reindex(yrs).fillna(0).values
        S[i], N[i] = s, n; pt[k] = float(s.sum() / n.sum()) if n.sum() else np.nan
    M = (W @ S.T) / np.where(W @ N.T > 0, W @ N.T, np.nan)      # (nb, ncells)
    return pt, M


def reg_boot(g, v, nb=2000):
    """OLS of v on hot, dry, hot*dry with a year-cluster bootstrap via per-year sufficient statistics"""
    gg = g.dropna(subset=[v]); yrs = np.sort(gg.year.unique()); W = year_weights(yrs, nb)
    X = np.column_stack([np.ones(len(gg)), gg.hot.values, gg.dry.values, (gg.hot & gg.dry).values]).astype(float); yv = gg[v].values
    XtX = np.array([X[gg.year.values == y].T @ X[gg.year.values == y] for y in yrs]); Xty = np.array([X[gg.year.values == y].T @ yv[gg.year.values == y] for y in yrs])
    b = np.linalg.lstsq(X, yv, rcond=None)[0]; out = []
    for w in W:
        A_ = np.tensordot(w, XtX, 1); c_ = w @ Xty
        try: out.append(np.linalg.solve(A_, c_))
        except np.linalg.LinAlgError: pass
    return b, np.array(out)


CP = {"definition": "July-August days with >=3 matched midday hours; hot = ERA5 midday Ta in the warmest fraction of each summer's Jul-Aug days; "
                    "dry = rainfed 0-125 cm storage minus its day-of-year climatology below the pooled (all years, both crops) median or in the lowest tercile; "
                    "uncertainty from a year-cluster bootstrap of pooled days"}
for hq, split, months in ((0.8, "median", (7, 8)), (0.9, "median", (7, 8)), (0.8, "tercile", (7, 8)), (0.8, "median", (6, 7, 8))):
    key = f"hot_top{int(round((1 - hq) * 100))}pct_{split}_{'JA' if months == (7, 8) else 'JJA'}"
    x = DY[DY.month.isin(months)].copy()
    x["hot"] = x.groupby("year").ta_era.transform(lambda v: v >= v.quantile(hq))
    if split == "median":
        x["dry"] = x.s3c < x.s3c.median(); x["use"] = True
    else:
        qq = x.s3c.quantile([1 / 3, 2 / 3]).values; t = np.digitize(x.s3c, qq); x["dry"] = t == 0; x["use"] = t != 1
    x = x[x.use]
    out = {}
    for c in ("maize", "soy"):
        g = x[x.crop == c]
        cells = {k: g[(g.hot == k.startswith("hot")) & (g.dry == k.endswith("dry"))] for k in CELLS}
        oc = {"n_days": {k: int(len(v)) for k, v in cells.items()}, "n_years": {k: int(v.year.nunique()) for k, v in cells.items()},
              "ta_era": {k: float(v.ta_era.mean()) for k, v in cells.items()}, "s3c": {k: float(v.s3c.mean()) for k, v in cells.items()},
              "frac_august": {k: float((v.month == 8).mean()) for k, v in cells.items()}, "sw": {k: float(v.sw.mean()) for k, v in cells.items()}}
        for v in ("dle", "dh", "def", "dta", "dgpp", "ef2", "ef3", "h2", "h3", "le2", "le3"):
            pt, bs = cell_boot(g, v)
            oc[v] = {k: [pt[k], float(np.nanpercentile(bs[:, i], 2.5)), float(np.nanpercentile(bs[:, i], 97.5))] for i, k in enumerate(CELLS)}
            b, bb = reg_boot(g, v)
            oc[v]["reg"] = {nm: [float(b[i]), float(np.percentile(bb[:, i], 2.5)), float(np.percentile(bb[:, i], 97.5))]
                            for i, nm in enumerate(("cool_wet", "hot_effect", "dry_effect", "synergy"))}
            oc[v]["reg"]["synergy_frac_gt0"] = float((bb[:, 3] > 0).mean())
            oc[v]["compound_minus_benign"] = [float(pt["hot_dry"] - pt["cool_wet"]), *np.nanpercentile(bs[:, 0] - bs[:, 3], [2.5, 97.5]).tolist()]
        out[c] = oc
    # crop difference per cell, bootstrap over years independently in each crop
    for v in ("dle", "dh", "def", "dta"):
        out[f"cropdiff_{v}"] = {}
        for k in CELLS:
            pm_ = x[(x.crop == "maize") & (x.hot == k.startswith("hot")) & (x.dry == k.endswith("dry"))].groupby("year")[v].mean().values
            ps_ = x[(x.crop == "soy") & (x.hot == k.startswith("hot")) & (x.dry == k.endswith("dry"))].groupby("year")[v].mean().values
            out[f"cropdiff_{v}"][k] = boot_diff(pm_, ps_)
        # crop difference in synergy
        bm = reg_boot(x[x.crop == "maize"], v)[1][:, 3]; bs_ = reg_boot(x[x.crop == "soy"], v)[1][:, 3]
        n_ = min(len(bm), len(bs_)); dd = bm[:n_] - bs_[:n_]
        out[f"cropdiff_{v}"]["synergy"] = [float(out["maize"][v]["reg"]["synergy"][0] - out["soy"][v]["reg"]["synergy"][0]),
                                          float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5))]
    CP[key] = out
    print("\nCOMPOUND", key)
    for c in ("maize", "soy"):
        oc = out[c]
        print("  %-5s n days %s  Aug share %s" % (c, oc["n_days"], {k: round(v, 2) for k, v in oc["frac_august"].items()}))
        for v in ("dle", "dh", "def", "dta"):
            print("    %-4s " % v + "  ".join("%s %+.2f [%+.2f,%+.2f]" % (k, *oc[v][k]) for k in CELLS)
                  + "  | reg: hot %+.2f dry %+.2f synergy %+.2f [%+.2f,%+.2f] P>0=%.2f" % (oc[v]["reg"]["hot_effect"][0], oc[v]["reg"]["dry_effect"][0], *oc[v]["reg"]["synergy"], oc[v]["reg"]["synergy_frac_gt0"]))
        print("    EF irr: " + "  ".join("%s %.2f" % (k, oc["ef2"][k][0]) for k in CELLS) + " | EF rain: " + "  ".join("%s %.2f" % (k, oc["ef3"][k][0]) for k in CELLS))
        print("    H irr:  " + "  ".join("%s %+.0f" % (k, oc["h2"][k][0]) for k in CELLS) + " | H rain: " + "  ".join("%s %+.0f" % (k, oc["h3"][k][0]) for k in CELLS))
    print("  crop diff dLE: " + "  ".join("%s %+.1f [%+.1f,%+.1f]" % (k, *out["cropdiff_dle"][k][:3]) for k in CELLS)
          + "  synergy diff %+.1f [%+.1f,%+.1f]" % tuple(out["cropdiff_dle"]["synergy"]))
jdump("compound", CP)

# ============ 4. the manuscript's tercile test, de-seasonalised (check on part B, section 5) ============
CT2 = {"definition": "Jul-Aug days, rainfed storage minus day-of-year climatology, pooled terciles; and the irrigated-rainfed LE contrast by month (all crop-matched years)"}
x = DY[DY.month.isin([7, 8])].copy(); qq = x.s3c.quantile([1 / 3, 2 / 3]).values; x["t"] = np.digitize(x.s3c, qq)
for c in ("maize", "soy"):
    o = {}
    for t, nm in ((0, "driest"), (1, "middle"), (2, "wettest")):
        xx = x[(x.crop == c) & (x.t == t)]; per = xx.groupby("year").dle.mean()
        o[nm] = {"dLE": boot(per.values), "n_days": int(len(xx)), "n_years": int(len(per)), "frac_august": float((xx.month == 8).mean())}
    o["by_month"] = {str(m): boot(DY[(DY.crop == c) & (DY.month == m)].groupby("year").dle.mean().values) for m in (6, 7, 8)}
    CT2[c] = o
    print("TERCILE-DESEAS %-5s " % c + "  ".join("%s %.1f [%.1f,%.1f] (%dd/%dy)" % (nm, *o[nm]["dLE"], o[nm]["n_days"], o[nm]["n_years"]) for nm in ("driest", "middle", "wettest"))
          + " | by month " + " ".join("%s %.1f" % (m, o["by_month"][m][0]) for m in ("6", "7", "8")))
jdump("conditional_deseasonalised", CT2)
