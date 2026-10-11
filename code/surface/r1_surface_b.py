"""R1 surface analyses, part B: conditional demand responses (physical units, year-clustered uncertainty),
diurnal structure, hot days (common ERA5 temperature series, identical dates), soil-water depletion with
year-clustered intervals and initial-wetness adjustment, Teuling-type conditional contrast, dryness index."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd
from r1_common import *

d = load()
p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
NB = 1000


def wetdays(df, thr=2.0):
    r = df.groupby("date").P_ERA.sum(); w = r[r > thr].index
    return set(w) | set(w + pd.Timedelta(days=1))


# ============ 1. demand responses in physical units ============
def fit(x, ycol):
    X = np.column_stack([np.ones(len(x)), x.VPD_F.values, x.SW_IN_F.values, x.Sroot.values])
    return np.linalg.lstsq(X, x[ycol].values, rcond=None)[0]


def crop_fit(x, ycol, nb=NB):
    """x has columns year + model columns; coefficient on VPD with a year-cluster bootstrap"""
    b0 = fit(x, ycol)[1]
    yrs = x.year.unique(); groups = {y: x[x.year == y] for y in yrs}; bs = []
    for _ in range(nb):
        sel = rng().choice(yrs, len(yrs))
        bs.append(fit(pd.concat([groups[y] for y in sel]), ycol)[1])
    return b0, np.array(bs)


VR, CURVES = {}, []
for s in S:
    wd = wetdays(d[s])
    x = p[s].reset_index()
    x = x[(x.month.isin([7, 8])) & (x.SW_IN_F >= 600) & (~x.date.isin(wd))]
    x["crop"] = [croplab(s, y)[0] for y in x.year]
    x = x.dropna(subset=["LE_F_MDS", "VPD_F", "SW_IN_F", "Sroot", "crop"])
    lo = max(x[x.crop == c].VPD_F.quantile(.05) for c in ("maize", "soy"))
    hi = min(x[x.crop == c].VPD_F.quantile(.95) for c in ("maize", "soy"))
    x = x[x.VPD_F.between(lo, hi)]
    for ycol, nm in (("LE_F_MDS", "LE"), ("GPP_NT_VUT_REF", "GPP_NT"), ("GPP_DT_VUT_REF", "GPP_DT")):
        xx = x.dropna(subset=[ycol]); res = {}
        bs = {}
        for c in ("maize", "soy"):
            g = xx[xx.crop == c]
            b, bb = crop_fit(g, ycol); bs[c] = bb
            res[c] = {"b_vpd": float(b), "ci": [float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))],
                      "n_years": int(g.year.nunique()), "n_days": int(g.date.nunique()), "n_hours": int(len(g)),
                      "r_vpd_sw": float(g[["VPD_F", "SW_IN_F"]].corr().iloc[0, 1]),
                      "r_vpd_ta": float(g[["VPD_F", "TA_F"]].corr().iloc[0, 1])}
        dd = bs["soy"] - bs["maize"]
        res["soy_minus_maize"] = [float(res["soy"]["b_vpd"] - res["maize"]["b_vpd"]),
                                  float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5)), float((dd < 0).mean())]
        res["vpd_support_hpa"] = [float(lo), float(hi)]
        VR[f"{s}|{nm}"] = res
        print("VPD %-7s %-6s maize %+6.2f [%+.2f,%+.2f] (%dy %dd %dh)  soy %+6.2f [%+.2f,%+.2f] (%dy %dd %dh)  diff %+.2f [%+.2f,%+.2f] P<0=%.3f" % (
            s, nm, res["maize"]["b_vpd"], *res["maize"]["ci"], res["maize"]["n_years"], res["maize"]["n_days"], res["maize"]["n_hours"],
            res["soy"]["b_vpd"], *res["soy"]["ci"], res["soy"]["n_years"], res["soy"]["n_days"], res["soy"]["n_hours"], *res["soy_minus_maize"]))
    # binned response curves: LE vs VPD at 700-900 W m-2, Jul-Aug, dry days
    g = x[x.SW_IN_F.between(700, 900)]
    for c in ("maize", "soy"):
        gc = g[g.crop == c]
        for b0 in np.arange(6, 34, 3):
            gb = gc[(gc.VPD_F >= b0) & (gc.VPD_F < b0 + 3)]
            per = gb.groupby("year").LE_F_MDS.mean()
            if len(per) < 3 or len(gb) < 30: continue
            bb = rng().choice(per.values, (2000, len(per))).mean(1)
            CURVES.append(dict(site=s, crop=c, vpd=b0 + 1.5, LE=float(gb.LE_F_MDS.mean()), lo=float(np.percentile(bb, 2.5)),
                               hi=float(np.percentile(bb, 97.5)), n_years=int(len(per)), n_hours=int(len(gb))))
pd.DataFrame(CURVES).to_csv(f"{R}/vpd_curves.csv", index=False)
jdump("vpd_response", VR)

# ============ 2. diurnal ============
aa, bb_ = matched(midday(d["US-Ne2"], (0, 23)), midday(d["US-Ne3"], (0, 23)))
DI, rows = {}, []
for c in ("maize", "soy"):
    ys = used[c]
    for h in range(5, 20):
        ma, mb = aa[(aa.index.hour == h) & aa.index.year.isin(ys)], bb_[(bb_.index.hour == h) & bb_.index.year.isin(ys)]
        if len(ma) < 200: continue
        dle = (ma.LE_F_MDS - mb.LE_F_MDS).groupby(ma.index.year).mean().values
        dh = (ma.H_F_MDS - mb.H_F_MDS).groupby(ma.index.year).mean().values
        rows.append(dict(crop=c, hour=h, dLE=boot(dle), dH=boot(dh)))
dfd = pd.DataFrame([dict(crop=r["crop"], hour=r["hour"], dLE=r["dLE"][0], dLE_lo=r["dLE"][1], dLE_hi=r["dLE"][2],
                         dH=r["dH"][0], dH_lo=r["dH"][1], dH_hi=r["dH"][2]) for r in rows])
dfd.to_csv(f"{R}/diurnal.csv", index=False)
for c in ("maize", "soy"):
    g = dfd[dfd.crop == c].set_index("hour")
    pk = int(g.dLE.idxmax())
    DI[c] = {"peak": float(g.dLE.max()), "peak_hour": pk, "daylight_mean": float(g.dLE.mean()),
             "midday_mean_hourly": float(g.loc[11:15].dLE.mean())}
    DI[c]["attenuation"] = DI[c]["midday_mean_hourly"] / DI[c]["daylight_mean"]
jdump("diurnal", DI); print("DIURNAL", DI)

# ============ 3. hot days ============
def daily(a, b):
    g = pd.DataFrame(dict(date=a.date.values, year=a.index.year, ta_era=a.TA_ERA.values,
                          le2=a.LE_F_MDS.values, le3=b.LE_F_MDS.values, h2=a.H_F_MDS.values, h3=b.H_F_MDS.values,
                          a2=a.A.values, a3=b.A.values, ta2=a.TA_F.values, ta3=b.TA_F.values,
                          vpd2=a.VPD_F.values, vpd3=b.VPD_F.values, s2=a.Sroot.values, s3=b.Sroot.values,
                          tmean=(a.TA_F.values + b.TA_F.values) / 2))
    n = g.groupby("date").size()
    g = g.groupby(["year", "date"]).mean().reset_index()
    g = g[g.date.map(n) >= 3]
    g["ef2"] = g.le2 / g.a2; g["ef3"] = g.le3 / g.a3
    return g
DY = daily(A, B)
DY["crop"] = [croplab("US-Ne2", y)[0] if croplab("US-Ne2", y)[0] == croplab("US-Ne3", y)[0] else None for y in DY.year]
DY = DY[DY.year.isin(used["maize"] + used["soy"])]
HD = {}
for defn, col in (("era5", "ta_era"), ("tower_mean", "tmean")):
    DY["hot"] = DY.groupby("year")[col].transform(lambda v: v >= v.quantile(.9))
    out = {"criteria": {}}
    for c in ("maize", "soy"):
        g = DY[DY.crop == c]
        hot, nor = g[g.hot], g[~g.hot]
        out["criteria"][c] = {"n_hot_days": int(len(hot)), "ta_era_hot": float(hot.ta_era.mean()), "ta_era_normal": float(nor.ta_era.mean()),
                              "vpd_hot": float(((hot.vpd2 + hot.vpd3) / 2).mean()), "vpd_normal": float(((nor.vpd2 + nor.vpd3) / 2).mean())}
        cell = {}
        for f in ("2", "3"):
            for v in ("ef", "h", "le", "a", "vpd", "s", "ta"):
                ph = hot.groupby("year")[v + f].mean(); pn = nor.groupby("year")[v + f].mean()
                cell[f"{v}{f}_hot"] = float(hot[v + f].mean()); cell[f"{v}{f}_normal"] = float(nor[v + f].mean())
                cell[f"{v}{f}_change"] = boot((ph - pn).dropna().values)
        dta_h = (hot.groupby("year").ta3.mean() - hot.groupby("year").ta2.mean())
        dta_n = (nor.groupby("year").ta3.mean() - nor.groupby("year").ta2.mean())
        cell["dTa_rain_minus_irr_normal"] = boot(dta_n.values); cell["dTa_rain_minus_irr_hot"] = boot(dta_h.values)
        cell["dTa_change_hot_minus_normal"] = boot((dta_h - dta_n).dropna().values)
        cell["frac_hot_irrigated_EF_gt1"] = float((hot.ef2 > 1).mean())
        out[c] = cell
    # crop x hot-day interaction for EF, H, LE at each field (difference of per-year changes)
    for f in ("2", "3"):
        for v in ("ef", "h", "le"):
            ch = {}
            for c in ("maize", "soy"):
                g = DY[DY.crop == c]
                ch[c] = (g[g.hot].groupby("year")[v + f].mean() - g[~g.hot].groupby("year")[v + f].mean()).dropna().values
            out[f"interaction_{v}{f}"] = boot_diff(ch["maize"], ch["soy"])
    ch = {}
    for c in ("maize", "soy"):
        g = DY[DY.crop == c]
        h_ = g[g.hot].groupby("year"); n_ = g[~g.hot].groupby("year")
        ch[c] = ((h_.ta3.mean() - h_.ta2.mean()) - (n_.ta3.mean() - n_.ta2.mean())).dropna().values
    out["interaction_dTa_change"] = boot_diff(ch["maize"], ch["soy"])
    HD[defn] = out
jdump("hotdays", HD)
H = HD["era5"]
for c in ("maize", "soy"):
    o = H[c]
    print("HOT %-6s n=%d  EF irr %.3f->%.3f (%+.3f [%+.3f,%+.3f])  EF rain %.3f->%.3f (%+.3f [%+.3f,%+.3f])  H irr %.0f->%.0f  H rain %.0f->%.0f  dTa %.2f->%.2f chg %+.2f [%+.2f,%+.2f]" % (
        c, H["criteria"][c]["n_hot_days"], o["ef2_normal"], o["ef2_hot"], *o["ef2_change"], o["ef3_normal"], o["ef3_hot"], *o["ef3_change"],
        o["h2_normal"], o["h2_hot"], o["h3_normal"], o["h3_hot"], o["dTa_rain_minus_irr_normal"][0], o["dTa_rain_minus_irr_hot"][0], *o["dTa_change_hot_minus_normal"]))
    print("      H irr change %+.0f [%+.0f,%+.0f]  H rain change %+.0f [%+.0f,%+.0f]  irrigated hot H mean %.1f  frac EF>1 %.2f" % (
        *o["h2_change"], *o["h3_change"], o["h2_hot"], o["frac_hot_irrigated_EF_gt1"]))
for k in [k for k in H if k.startswith("interaction")]:
    print("HOT %-22s %+.3f [%+.3f,%+.3f] P>0=%.3f" % (k, *H[k]))
print("HOT criteria", H["criteria"])

# ============ 4. soil-water depletion ============
def events(df, col, tol):
    dm = df[df.month.isin([6, 7, 8])].groupby("date")[col].mean().dropna()
    v, t = dm.values, dm.index; out = []; i = 0
    while i < len(v) - 1:
        j = i
        while j + 1 < len(v) and (t[j + 1] - t[j]).days == 1 and v[j + 1] <= v[j] + tol: j += 1
        if j - i >= 3: out.append(dict(year=t[i].year, start=t[i], dur=j - i, v0=v[i], rate=(v[i] - v[j]) / (j - i)))
        i = j + 1
    return pd.DataFrame(out)
DP, EVS = {}, []
for s in S:
    for c in ("maize", "soy"):
        ys = [y for y in YEARS if croplab(s, y)[0] == c]
        x = d[s][d[s].year.isin(ys)]
        for lay, col, tol in (("10cm", "SWC_F_MDS_1", 0.05), ("25cm", "SWC_F_MDS_2", 0.05), ("root", "Sroot", 0.5)):
            e = events(x, col, tol)
            if not len(e): continue
            e = e[(e.rate > 0)]
            e["site"], e["crop"], e["layer"] = s, c, lay; EVS.append(e)
EV = pd.concat(EVS)
EV.to_csv(f"{R}/depletion_events.csv", index=False)
for s in S:
    for lay in ("10cm", "25cm", "root"):
        o = {}
        per = {}
        for c in ("maize", "soy"):
            e = EV[(EV.site == s) & (EV.crop == c) & (EV.layer == lay)]
            if len(e) < 5: continue
            py = e.groupby("year").rate.mean(); per[c] = py.values
            o[c] = {"rate": boot(py.values), "n_events": int(len(e)), "n_years": int(len(py)),
                    "mean_duration_d": float(e.dur.mean()), "mean_initial": float(e.v0.mean())}
        if len(per) == 2:
            o["maize_minus_soy"] = boot_diff(per["maize"], per["soy"])
            e = EV[(EV.site == s) & (EV.layer == lay)]
            # initial-wetness adjustment: rate ~ maize + v0, year-cluster bootstrap
            X = lambda g: np.column_stack([np.ones(len(g)), (g.crop == "maize").values, g.v0.values])
            b0 = np.linalg.lstsq(X(e), e.rate.values, rcond=None)[0][1]
            yrs = e.year.unique(); grp = {y: e[e.year == y] for y in yrs}; bs = []
            for _ in range(NB):
                g = pd.concat([grp[y] for y in rng().choice(yrs, len(yrs))])
                if g.crop.nunique() < 2: continue
                bs.append(np.linalg.lstsq(X(g), g.rate.values, rcond=None)[0][1])
            o["maize_effect_at_common_initial"] = [float(b0), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
        DP[f"{s}|{lay}"] = o
        if "maize" in o and "soy" in o:
            print("DEPL %-7s %-5s maize %.2f [%.2f,%.2f] (%de/%dy) soy %.2f [%.2f,%.2f] (%de/%dy) diff %+.2f [%+.2f,%+.2f] adj %+.2f [%+.2f,%+.2f]" % (
                s, lay, *o["maize"]["rate"], o["maize"]["n_events"], o["maize"]["n_years"], *o["soy"]["rate"], o["soy"]["n_events"], o["soy"]["n_years"],
                *o["maize_minus_soy"][:3], *o["maize_effect_at_common_initial"]))
# sensor continuity audit: JJA daily coverage per depth, min across years
aud = {}
for s in S:
    x = d[s][d[s].month.isin([6, 7, 8])]
    for col in DZ:
        cov = x.groupby("year")[col].apply(lambda v: v.notna().mean())
        aud[f"{s}|{col}"] = {"min_year_coverage": float(cov.min()), "years_below_80pct": [int(y) for y in cov[cov < .8].index],
                             "range": [float(x[col].min()), float(x[col].max())]}
DP["sensor_audit"] = aud
jdump("depletion", DP)
print("AUDIT", {k: v["years_below_80pct"] for k, v in aud.items() if v["years_below_80pct"]})

# ============ 5. Teuling-type conditional contrast ============
DY2 = DY.copy()
DY2["dle"] = DY2.le2 - DY2.le3
CT, BINS = {}, []
for c in ("maize", "soy"):
    g = DY2[DY2.crop == c].dropna(subset=["dle", "s3", "vpd3"])
    for xcol, nm in (("s3", "rainfed_storage_mm"), ("ta_era", "ta_era")):
        b = np.polyfit(g[xcol], g.dle, 1)[0]
        yrs = g.year.unique(); grp = {y: g[g.year == y] for y in yrs}; bs = []
        for _ in range(NB):
            gg = pd.concat([grp[y] for y in rng().choice(yrs, len(yrs))]); bs.append(np.polyfit(gg[xcol], gg.dle, 1)[0])
        CT[f"{c}|{nm}"] = {"slope": float(b), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                           "n_days": int(len(g)), "n_years": int(len(yrs)), "boot": bs}
# crop difference in slopes and binned means by pooled terciles of rainfed storage anomaly (within-year)
DY2["s3_anom"] = DY2.s3 - DY2.groupby("year").s3.transform("mean")
q = DY2.s3_anom.quantile([1 / 3, 2 / 3]).values
DY2["tercile"] = np.digitize(DY2.s3_anom, q)
for c in ("maize", "soy"):
    for t in (0, 1, 2):
        g = DY2[(DY2.crop == c) & (DY2.tercile == t)]
        per = g.groupby("year").dle.mean().dropna()
        BINS.append(dict(crop=c, tercile=int(t), dLE=boot(per.values), n_days=int(len(g)), s3_anom=float(g.s3_anom.mean())))
for nm in ("rainfed_storage_mm", "ta_era"):
    dd = np.array(CT[f"maize|{nm}"]["boot"]) - np.array(CT[f"soy|{nm}"]["boot"])
    CT[f"diff|{nm}"] = [float(CT[f"maize|{nm}"]["slope"] - CT[f"soy|{nm}"]["slope"]), float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5)), float((dd < 0).mean())]
for k in list(CT):
    if isinstance(CT[k], dict): CT[k].pop("boot", None)
# dry-tercile minus wet-tercile change in contrast, by crop
for c in ("maize", "soy"):
    g = DY2[DY2.crop == c]
    py = g.groupby(["year", "tercile"]).dle.mean().unstack()
    dlt = (py[0] - py[2]).dropna().values
    CT[f"{c}|dry_minus_wet_tercile"] = boot(dlt)
    CT[f"{c}|dry_minus_wet_values"] = dlt.tolist()
CT["interaction_dry_minus_wet"] = boot_diff(CT["maize|dry_minus_wet_values"], CT["soy|dry_minus_wet_values"])
CT["bins"] = BINS
jdump("conditional", CT)
for k, v in CT.items():
    if k != "bins" and not k.endswith("values"): print("COND", k, v)
for b in BINS: print("  BIN", b["crop"], b["tercile"], "%.1f [%.1f,%.1f]" % tuple(b["dLE"]), b["n_days"], "%.0f" % b["s3_anom"])

# ============ 6. dryness indices (rainfed field) ============
x = p["US-Ne3"]
z10 = x.groupby(x.index.year).SWC_F_MDS_1.mean(); zr = x.groupby(x.index.year).Sroot.mean()
DI2 = pd.DataFrame({"z10": (z10 - z10.mean()) / z10.std(), "zroot": (zr - zr.mean()) / zr.std()})
DI2.to_csv(f"{R}/dryness.csv")
jdump("dryness", {"z10": DI2.z10.round(3).to_dict(), "zroot": DI2.zroot.round(3).to_dict()})
print(DI2.round(2).T.to_string())
# local demand excess
vm = x[x.index.year.isin(used["maize"])].VPD_F.mean()
jdump("local_vpd", {"rainfed_midday_vpd_maize_years": float(vm)})
print("rainfed midday VPD in maize years %.2f hPa" % vm)
