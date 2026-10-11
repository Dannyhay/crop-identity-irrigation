"""R1 surface analyses, part A: primary contrasts and their robustness.
Table 1, Table 2 (nested crop-label tiers), annual pair-years, leave-one-year-out, weather overlap,
mature-canopy window, epochs and trends, between-irrigated-field offsets, Ne1-Ne3 corroboration,
energy-balance closure scenarios, absolute soil water, recorded irrigation, bulk conductance checks."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd
from r1_common import *

d = load()
p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
VARS = {"LE": "LE_F_MDS", "H": "H_F_MDS", "A": "A", "Rn": "NETRAD", "EF": "EF", "gs": "gs", "omega": "omega",
        "GPP_NT": "GPP_NT_VUT_REF", "GPP_DT": "GPP_DT_VUT_REF", "NEE": "NEE_meas", "WUE": "WUE",
        "SWC10": "SWC_F_MDS_1", "SWC25": "SWC_F_MDS_2", "SWC50": "SWC_F_MDS_3", "SWC100": "SWC_F_MDS_4",
        "Sroot": "Sroot", "VPD": "VPD_F", "Ta": "TA_F"}

# ---------------- Table 1 and the sample ----------------
yrs = {c: crop_years("US-Ne2", "US-Ne3", c) for c in ("maize", "soy")}
T1, per = {}, {}
for k, v in VARS.items():
    per[k] = {c: annual(A, B, yrs[c], v) for c in ("maize", "soy")}
    T1[k] = {"maize": boot(per[k]["maize"][0]), "soy": boot(per[k]["soy"][0]),
             "interaction": boot_diff(per[k]["maize"][0], per[k]["soy"][0])}
used = {c: per["LE"][c][1] for c in ("maize", "soy")}
jdump("sample", {"years_maize": used["maize"], "years_soy": used["soy"], "n_maize": len(used["maize"]),
                 "n_soy": len(used["soy"]), "matched_midday_hours": int(len(A)),
                 "matched_midday_hours_cropmatched": int(sum(((A.index.year == y).sum()) for y in used["maize"] + used["soy"]))})
jdump("table1", T1)
print("TABLE 1  maize n=%d %s\n         soy   n=%d %s" % (len(used["maize"]), used["maize"], len(used["soy"]), used["soy"]))
for k in VARS:
    t = T1[k]
    print("  %-7s maize %+8.3f [%+.3f,%+.3f]  soy %+8.3f [%+.3f,%+.3f]  int %+8.3f [%+.3f,%+.3f] P>0=%.3f" % (
        k, *t["maize"], *t["soy"], *t["interaction"]))

# ---------------- Table 2: nested label tiers ----------------
T2 = {}
for tier in ("documented", "confident", "all"):
    yy = {c: crop_years("US-Ne2", "US-Ne3", c, tier) for c in ("maize", "soy")}
    row = {}
    for k in ("LE", "EF", "GPP_NT", "H"):
        mz, um = annual(A, B, yy["maize"], VARS[k]); sy, us = annual(A, B, yy["soy"], VARS[k])
        row[k] = boot_diff(mz, sy); row["n_maize"], row["n_soy"] = len(um), len(us)
        row["years_maize"], row["years_soy"] = um, us
    T2[tier] = row
    print("TABLE 2 %-10s nm=%d ns=%d  dLE int %+.1f [%+.1f,%+.1f] dEF %+.3f [%+.3f,%+.3f]" % (
        tier, row["n_maize"], row["n_soy"], *row["LE"][:3], *row["EF"][:3]))
jdump("table2", T2)

# ---------------- annual pair-years for Fig. 2a (every year) ----------------
rows = []
for y in YEARS:
    sa, sb = A[A.index.year == y], B[B.index.year == y]
    c2, s2, o2 = croplab("US-Ne2", y); c3, s3, o3 = croplab("US-Ne3", y)
    rows.append(dict(year=y, crop_Ne2=c2, crop_Ne3=c3, matched=c2 == c3,
                     tier="documented" if (s2 == s3 == "documented") else "rule", n_hours=len(sa),
                     dLE=sa.LE_F_MDS.mean() - sb.LE_F_MDS.mean() if len(sa) else np.nan,
                     dH=sa.H_F_MDS.mean() - sb.H_F_MDS.mean() if len(sa) else np.nan,
                     dEF=sa.EF.mean() - sb.EF.mean() if len(sa) else np.nan))
AN = pd.DataFrame(rows); AN.to_csv(f"{R}/annual_Ne2_Ne3.csv", index=False)

# ---------------- leave-one-year-out ----------------
mz, sy = per["LE"]["maize"][0], per["LE"]["soy"][0]
loo = [float(np.delete(mz, i).mean() - sy.mean()) for i in range(len(mz))] + \
      [float(mz.mean() - np.delete(sy, i).mean()) for i in range(len(sy))]
jdump("loyo", {"LE_interaction_min": min(loo), "LE_interaction_max": max(loo)})
print("LOYO interaction range %.1f to %.1f" % (min(loo), max(loo)))

# ---------------- weather overlap between maize and soybean years ----------------
def yearmean(df, years, col, months=(6, 7, 8), hrs=(11, 15)):
    x = df[(df.month.isin(months)) & (df.hour.between(*hrs))]
    return np.array([x[x.year == y][col].mean() for y in years])
met = {}
raw3 = d["US-Ne3"]
for k, col in (("Ta_ERA", "TA_ERA"), ("VPD_ERA", "VPD_ERA"), ("SW_IN", "SW_IN_F"), ("Ta_rainfed", "TA_F"), ("VPD_rainfed", "VPD_F"), ("SWC10_rainfed", "SWC_F_MDS_1"),
               ("Sroot_rainfed", "Sroot")):
    a_ = yearmean(raw3, used["maize"], col); b_ = yearmean(raw3, used["soy"], col)
    met[k] = {"maize": boot(a_), "soy": boot(b_), "diff": boot_diff(a_, b_)}
jja = raw3[raw3.month.isin([6, 7, 8])]
pm = np.array([jja[jja.year == y].P_ERA.sum() for y in used["maize"]]); ps = np.array([jja[jja.year == y].P_ERA.sum() for y in used["soy"]])
met["P_ERA_JJA_relative"] = {"maize_over_soy_ratio": float(pm.mean() / ps.mean()), "diff_frac": [float(x / ps.mean()) for x in boot_diff(pm, ps)[:3]]}  # ERA5 P used only in relative terms (absolute amounts implausible in this product)
jdump("weather", met)
for k, v in met.items():
    if "maize" in v: print("WEATHER %-15s maize %.2f soy %.2f diff %+.2f [%+.2f,%+.2f]" % (k, v["maize"][0], v["soy"][0], *v["diff"][:3]))

# ---------------- robustness: mature canopy, epochs, trends ----------------
rob = {}
Am, Bm = matched(midday(d["US-Ne2"], months=(7, 8)), midday(d["US-Ne3"], months=(7, 8)))
mzj, _ = annual(Am, Bm, used["maize"], "LE_F_MDS"); syj, _ = annual(Am, Bm, used["soy"], "LE_F_MDS")
rob["jul_aug"] = {"maize": boot(mzj), "soy": boot(syj), "interaction": boot_diff(mzj, syj)}
for nm, (y0, y1) in {"2001_2012": (2001, 2012), "2013_2024": (2013, 2024)}.items():
    m_ = [v for v, y in zip(mz, used["maize"]) if y0 <= y <= y1]; s_ = [v for v, y in zip(sy, used["soy"]) if y0 <= y <= y1]
    rob[nm] = {"n_maize": len(m_), "n_soy": len(s_), "interaction": boot_diff(m_, s_)}
for c, vals, ys in (("maize", mz, used["maize"]), ("soy", sy, used["soy"])):
    sl = np.polyfit(ys, vals, 1)[0]
    bs = []
    for _ in range(2000):
        i = rng().integers(0, len(ys), len(ys))
        if len(set(np.array(ys)[i])) > 2: bs.append(np.polyfit(np.array(ys)[i], vals[i], 1)[0])
    rob[f"trend_{c}"] = [float(sl * 10), float(np.percentile(bs, 2.5) * 10), float(np.percentile(bs, 97.5) * 10)]
jdump("robustness", rob)
print("ROBUST", json.dumps(rob)[:600])

# ---------------- between irrigated fields (replaces the 'noise floor') ----------------
a1, b1 = matched(p["US-Ne1"], p["US-Ne2"])
both = [y for y in YEARS if croplab("US-Ne1", y)[0] == "maize" and croplab("US-Ne2", y)[0] == "maize"]
off, uo = annual(a1, b1, both, "LE_F_MDS"); offH, _ = annual(a1, b1, both, "H_F_MDS")
bi = {"years": uo, "n": len(uo), "dLE": boot(off), "dLE_sd": float(np.std(off, ddof=1)), "dLE_values": off.tolist(),
      "dLE_absmean": float(np.mean(np.abs(off))), "dH": boot(offH),
      "irrig_rainfed_maize_minus_irrig_irrig": boot_diff(mz, off),
      "irrig_rainfed_maize_sd": float(np.std(mz, ddof=1)), "irrig_rainfed_soy_sd": float(np.std(sy, ddof=1))}
jdump("between_irrigated", bi)
print("Ne1-Ne2 both maize n=%d mean %+.2f [%+.2f,%+.2f] sd %.2f |mean| %.1f ; maize Ne2-Ne3 minus offset %+.1f [%+.1f,%+.1f]" % (
    bi["n"], *bi["dLE"], bi["dLE_sd"], bi["dLE_absmean"], *bi["irrig_rainfed_maize_minus_irrig_irrig"][:3]))

# ---------------- Ne1-Ne3 corroboration ----------------
a2, b2 = matched(p["US-Ne1"], p["US-Ne3"])
n1 = {}
for c in ("maize", "soy"):
    ys = crop_years("US-Ne1", "US-Ne3", c)
    o = {}
    for k in ("LE", "H", "EF", "GPP_NT", "VPD", "Ta"):
        v, u = annual(a2, b2, ys, VARS[k]); o[k] = boot(v); o["years"] = u; o["n"] = len(u)
    n1[c] = o
jdump("ne1_ne3", n1)
print("Ne1-Ne3 maize n=%d %s dLE %+.1f [%+.1f,%+.1f]  soy n=%d %s" % (n1["maize"]["n"], n1["maize"]["years"], *n1["maize"]["LE"],
                                                               n1["soy"]["n"], n1["soy"]["years"]))

# ---------------- energy-balance closure ----------------
cl = {}
for s in S:
    x = p[s]; x = x[x.NETRAD > 100]
    for c in ("maize", "soy"):
        ys = [y for y in YEARS if croplab(s, y)[0] == c]
        g = x[x.index.year.isin(ys)]
        if len(g) < 200: continue
        cl[f"{s}|{c}"] = float(g.A.sum() / g.NETRAD.sum())
# scenarios on the Ne2-Ne3 interaction
def scen(gfrac, mode):
    out = {}
    for c in ("maize", "soy"):
        vals = []
        for y in used[c]:
            sa, sb = A[A.index.year == y], B[B.index.year == y]
            ok = sa.NETRAD.notna() & sb.NETRAD.notna(); sa, sb = sa[ok], sb[ok]
            if len(sa) < 100: continue
            if mode == "common":                 # same factor on both fields: the pair-year mean closure
                k = (1 - gfrac) * (sa.NETRAD.sum() + sb.NETRAD.sum()) / (sa.A.sum() + sb.A.sum())
                vals.append(k * (sa.LE_F_MDS.mean() - sb.LE_F_MDS.mean()))
            elif mode == "differential":         # each field closed to its own Rn - G, Bowen ratio preserved
                ka = (1 - gfrac) * sa.NETRAD.sum() / sa.A.sum(); kb = (1 - gfrac) * sb.NETRAD.sum() / sb.A.sum()
                vals.append(ka * sa.LE_F_MDS.mean() - kb * sb.LE_F_MDS.mean())
            elif mode == "le_residual":          # residual assigned entirely to LE (H preserved)
                lea = (1 - gfrac) * sa.NETRAD - sa.H_F_MDS; leb = (1 - gfrac) * sb.NETRAD - sb.H_F_MDS
                vals.append(float(lea.mean() - leb.mean()))
        out[c] = vals
    return {"maize": boot(out["maize"]), "soy": boot(out["soy"]), "interaction": boot_diff(out["maize"], out["soy"])}
CS = {"closure_ratio_midday": cl}
for g in (0.0, 0.1):
    for mode in ("common", "differential", "le_residual"):
        CS[f"{mode}_G{g}"] = scen(g, mode)
jdump("closure", CS)
print("CLOSURE (LE+H)/Rn:", {k: round(v, 3) for k, v in cl.items()})
for k, v in CS.items():
    if k != "closure_ratio_midday": print("  %-20s dLE maize %+.1f soy %+.1f int %+.1f [%+.1f,%+.1f]" % (k, v["maize"][0], v["soy"][0], *v["interaction"][:3]))

# ---------------- absolute soil water by site, crop, depth ----------------
sw = {}
for s in S:
    for c in ("maize", "soy"):
        ys = [y for y in YEARS if croplab(s, y)[0] == c]
        g = p[s][p[s].index.year.isin(ys)]
        if len(g) < 500: continue
        sw[f"{s}|{c}"] = {k: [float(g[col].mean()), float(g[col].quantile(.25)), float(g[col].quantile(.75))]
                          for k, col in (("SWC10", "SWC_F_MDS_1"), ("SWC25", "SWC_F_MDS_2"), ("SWC50", "SWC_F_MDS_3"),
                                         ("SWC100", "SWC_F_MDS_4"), ("Sroot", "Sroot"))}
jdump("swc_absolute", sw)
for k, v in sw.items(): print("SWC %-14s " % k + "  ".join("%s %.1f" % (a, b[0]) for a, b in v.items()))
# storage-contrast ratio (shown to be unstable, not used causally)
rat = []
mzs, sys_ = per["SWC10"]["maize"][0], per["SWC10"]["soy"][0]
for _ in range(NBOOT):
    i = rng().integers(0, len(mz), len(mz)); j = rng().integers(0, len(sy), len(sy))
    rat.append((mz[i].mean() / mzs[i].mean()) / (sy[j].mean() / sys_[j].mean()))
rat = np.array(rat)
jdump("storage_ratio", {"point": float((mz.mean() / mzs.mean()) / (sy.mean() / sys_.mean())),
                         "p2.5": float(np.percentile(rat, 2.5)), "p97.5": float(np.percentile(rat, 97.5)),
                         "frac_negative_or_gt10": float(((rat < 0) | (rat > 10)).mean())})
print("STORAGE RATIO point %.2f, 95%% [%.2f, %.2f]" % ((mz.mean() / mzs.mean()) / (sy.mean() / sys_.mean()), np.percentile(rat, 2.5), np.percentile(rat, 97.5)))

# ---------------- recorded irrigation (Morris et al. 2024) ----------------
irr = {"US-Ne1": {"2019": 130, "2022": 299}, "US-Ne2": {"2021": 88, "2022": 251}}
an = AN.set_index("year")
a13, b13 = matched(p["US-Ne1"], p["US-Ne3"])
rec = {"Ne2_2021_maize_dLE": float(an.loc[2021, "dLE"]), "Ne2_2022_soy_dLE": float(an.loc[2022, "dLE"]),
       "Ne1_2019_maize_dLE": float(a13[a13.index.year == 2019].LE_F_MDS.mean() - b13[b13.index.year == 2019].LE_F_MDS.mean()),
       "Ne1_2022_soy_dLE": float(a13[a13.index.year == 2022].LE_F_MDS.mean() - b13[b13.index.year == 2022].LE_F_MDS.mean()),
       "irrigation_mm": irr}
jdump("irrigation_records", rec); print("IRRIG", rec)

# ---------------- bulk conductance: rain screen, closure, Penman-Monteith aerodynamic substitution ----------------
def daily_rain(df):
    return df.groupby("date").P_ERA.sum()
gsr = {}
for nm, screen in (("baseline", None), ("rain_screened", "rain")):
    vals = {}
    for c in ("maize", "soy"):
        vv = []
        for y in used[c]:
            sa, sb = A[A.index.year == y], B[B.index.year == y]
            if screen == "rain":
                r = daily_rain(d["US-Ne3"]); wet = set(r[r > 2].index) | set((r[r > 2].index + pd.Timedelta(days=1)))
                keep = ~sa.date.isin(wet); sa, sb = sa[keep.values], sb[keep.values]
            if len(sa) < 50: continue
            vv.append(sa.gs.median() - sb.gs.median())
        vals[c] = vv
    gsr[nm] = {"maize": boot(vals["maize"]), "soy": boot(vals["soy"]), "interaction": boot_diff(vals["maize"], vals["soy"])}
coup = {}
for s in S:
    for c in ("maize", "soy"):
        ys = [y for y in YEARS if croplab(s, y)[0] == c]; g = p[s][p[s].index.year.isin(ys)]
        if len(g) < 500: continue
        coup[f"{s}|{c}"] = {"ra_median": float(g.ra.median()), "omega_median": float(g.omega.median()),
                            "gs_median": float(g.gs.median()), "r_SWC_VPD": float(g[["SWC_F_MDS_1", "VPD_F"]].dropna().corr().iloc[0, 1])}
# PM substitution: soybean-year LE recomputed with each field's maize-year median r_a (hour of day matched), g_s held
def pm(x, ra):
    rs = 1000 / x.gs
    return (x.s * x.A + x.rho * 1005 * x.vpd_kpa / ra) / (x.s + x.gam * (1 + rs / ra))
sub_ = {}
for s, df in (("US-Ne2", A), ("US-Ne3", B)):
    ys_m = [y for y in YEARS if croplab(s, y)[0] == "maize"]; ys_s = used["soy"]
    ram = p[s][p[s].index.year.isin(ys_m)].groupby(lambda t: t.hour).ra.median()
    g = df[df.index.year.isin(ys_s)].dropna(subset=["gs", "ra"]).copy()
    g["ra_m"] = g.index.hour.map(ram)
    sub_[s] = (pm(g, g.ra_m) - pm(g, g.ra)).groupby(g.index.year).mean()
dle_sub = (sub_["US-Ne2"] - sub_["US-Ne3"]).dropna()
gsr["pm_aero_substitution_soy_dLE_change"] = boot(dle_sub.values)
gsr["pm_aero_substitution_field_mean_LE_change"] = {k: float(v.mean()) for k, v in sub_.items()}
jdump("conductance", {"gs": gsr, "coupling": coup})
print("GS", {k: (v["interaction"] if isinstance(v, dict) and "interaction" in v else v) for k, v in gsr.items()})
print("COUPLING", json.dumps(coup, indent=0)[:900])

# physiological substitution: raise the irrigated soybean field's bulk conductance by the maize-minus-soybean
# difference in the irrigation response of median g_s, holding r_a and forcing; change in soybean-year dLE
dgs = T1["gs"]["interaction"][0]
g = A[A.index.year.isin(used["soy"])].dropna(subset=["gs", "ra"]).copy()
gplus = g.copy(); gplus["gs"] = g.gs + dgs
phys = (pm(gplus, gplus.ra) - pm(g, g.ra)).groupby(g.index.year).mean()
gsr["pm_physiological_substitution_soy_dLE_change"] = boot(phys.values)
gsr["dgs_used"] = float(dgs)
jdump("conductance", {"gs": gsr, "coupling": coup})
print("PM physiological substitution (+%.1f mm/s): soy dLE change %+.1f [%+.1f,%+.1f]" % (dgs, *gsr["pm_physiological_substitution_soy_dLE_change"]))
