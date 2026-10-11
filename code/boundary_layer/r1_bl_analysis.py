"""R1 boundary-layer statistics -> results/bl.json (all numbers in Sections 2.5-2.6, 3.5-3.8, Tables 4-5)."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, json, numpy as np, pandas as pd
W = os.environ.get("MEAD_WORK", WORK + ""); R = os.environ.get("MEAD_RESULTS", RESULTS + "")
V1 = V1REF + ""
rng = np.random.default_rng(7); NB = 5000
D = pd.read_csv(f"{W}/r1_campaign.csv")
# physical-state screen (only the cumulus configuration has failures: numerical blow-up of the mass-flux scheme)
phys = np.ones(len(D), bool)
for s_ in ("Ne2", "Ne3"):
    for t_ in ("", "14"):
        phys &= D[f"theta{t_}_{s_}"].between(280, 330) & D[f"h{t_}_{s_}"].between(50, 5000) & D[f"q{t_}_{s_}"].between(0.5, 40)
    if f"ac_max_{s_}" in D: phys &= ~(D[f"ac_max_{s_}"] > 0.9)
SCREEN = D[~phys].groupby("config").size().to_dict()
D = D[phys].copy()
for v in ("h", "q", "theta", "lcl", "margin", "h14", "q14", "theta14", "lcl14", "margin14", "LE_mid", "H_mid", "wth_int", "wq_int"):
    D[f"d{v}"] = D[f"{v}_Ne2"] - D[f"{v}_Ne3"]
OUT = {}


def ybm(g, col):
    """year-weighted mean (mean of annual means) with year-bootstrap interval"""
    py = g.groupby("year")[col].mean().dropna().values
    b = rng.choice(py, (NB, len(py))).mean(1)
    return [float(py.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))], py


def ydiff(g1, g2, col):
    a = g1.groupby("year")[col].mean().dropna().values; b = g2.groupby("year")[col].mean().dropna().values
    d = rng.choice(a, (NB, len(a))).mean(1) - rng.choice(b, (NB, len(b))).mean(1)
    return [float(a.mean() - b.mean()), float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5)), float((d < 0).mean())]


def contrasts(g):
    o = {}
    for c in ("maize", "soy"):
        gc = g[g.crop == c]; o[c] = {"n_days": int(len(gc)), "n_years": int(gc.year.nunique())}
        for v in ("dh", "dq", "dtheta", "dlcl", "dmargin", "dh14", "dq14", "dtheta14", "dmargin14"):
            o[c][v] = ybm(gc, v)[0]; o[c][v + "_daymean"] = float(gc[v].mean())
    for v in ("dh", "dq", "dtheta", "dlcl", "dmargin"):
        o[f"interaction_{v}"] = ydiff(g[g.crop == "maize"], g[g.crop == "soy"], v)
    return o


def crossing(g):
    def net(x):
        return 100 * ((x.cross_Ne2 & ~x.cross_Ne3).sum() - (~x.cross_Ne2 & x.cross_Ne3).sum()) / len(x)
    o = {}
    for c in ("maize", "soy"):
        x = g[g.crop == c]; yrs = x.year.unique(); grp = {y: x[x.year == y] for y in yrs}
        bs = [net(pd.concat([grp[y] for y in rng.choice(yrs, len(yrs))])) for _ in range(2000)]
        o[c] = dict(n=int(len(x)), frac_irrigated=float(x.cross_Ne2.mean()), frac_rainfed=float(x.cross_Ne3.mean()),
                    irrigated_only=int((x.cross_Ne2 & ~x.cross_Ne3).sum()), rainfed_only=int((~x.cross_Ne2 & x.cross_Ne3).sum()),
                    both=int((x.cross_Ne2 & x.cross_Ne3).sum()), neither=int((~x.cross_Ne2 & ~x.cross_Ne3).sum()),
                    net_pp=[float(net(x)), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], _b=np.array(bs),
                    t_cross_irrigated=float(x.t_cross_Ne2.median()), t_cross_rainfed=float(x.t_cross_Ne3.median()))
    dd = o["maize"].pop("_b") - o["soy"].pop("_b")
    o["crop_difference_net_pp"] = [o["maize"]["net_pp"][0] - o["soy"]["net_pp"][0], float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5)), float((dd > 0).mean())]
    return o


for cv in D.config.unique():
    g = D[D.config == cv].copy()
    OUT[f"contrasts_{cv}"] = contrasts(g)
    for col in ("cross_Ne2", "cross_Ne3"): g[col] = g[col].astype(bool)
    OUT[f"crossing_{cv}"] = crossing(g)
base = D[D.config == "ri031"].copy()
for col in ("cross_Ne2", "cross_Ne3"): base[col] = base[col].astype(bool)
nc = base[~base.cross_Ne2 & ~base.cross_Ne3]
OUT["contrasts_ri031_noncrossing"] = contrasts(nc)
# noise ensemble pooled
nz = D[D.config.str.startswith("noise")].groupby(["date", "year", "crop"], as_index=False).mean(numeric_only=True)
OUT["contrasts_noise_mean"] = contrasts(nz)

# ---------------- sensitivity table ----------------
sens = {}
b0 = D[D.config == "ri031"].set_index("date")
for cv in ("ri031", "ri024", "ri039", "beta01", "beta03", "divU5", "cu", "closure", "noise1", "noise2", "noise3"):
    g = D[D.config == cv].set_index("date"); ix = g.index.intersection(b0.index); g = g.loc[ix]
    sens[cv] = dict(h_Ne2=float(g.h_Ne2.mean()), shift_h=float((g.h_Ne2 - b0.loc[ix].h_Ne2).mean()),
                    shift_dh=float((g.dh - b0.loc[ix].dh).mean()),
                    dh_all=float(g.dh.mean()), dh_maize=float(g[g.crop == "maize"].dh.mean()), dh_soy=float(g[g.crop == "soy"].dh.mean()),
                    dq_maize=float(g[g.crop == "maize"].dq.mean()), dq_soy=float(g[g.crop == "soy"].dq.mean()),
                    dth_maize=float(g[g.crop == "maize"].dtheta.mean()), dth_soy=float(g[g.crop == "soy"].dtheta.mean()),
                    dmargin_maize=float(g[g.crop == "maize"].dmargin.mean()), dmargin_soy=float(g[g.crop == "soy"].dmargin.mean()),
                    net_cross_maize=OUT[f"crossing_{cv}"]["maize"]["net_pp"][0], net_cross_soy=OUT[f"crossing_{cv}"]["soy"]["net_pp"][0],
                    n_days=int(len(g)))
OUT["sensitivity"] = sens

# ---------------- transfer relationship ----------------
def ols(x, y):
    X = np.column_stack([np.ones(len(x)), x]); b = np.linalg.lstsq(X, y, rcond=None)[0]
    r2 = 1 - np.sum((y - X @ b) ** 2) / np.sum((y - y.mean()) ** 2); return b, r2
T = {}
g = base.dropna(subset=["dh", "dLE_mid"])
fits, boots = {}, {}
for c in ("maize", "soy"):
    x = g[g.crop == c]; b, r2 = ols(x.dLE_mid.values, x.dh.values); fits[c] = b
    yrs = x.year.unique(); grp = {y: x[x.year == y] for y in yrs}; bs = []
    for _ in range(2000):
        xx = pd.concat([grp[y] for y in rng.choice(yrs, len(yrs))]); bs.append(ols(xx.dLE_mid.values, xx.dh.values)[0])
    boots[c] = np.array(bs)
    T[c] = dict(n=int(len(x)), slope=float(b[1]), intercept=float(b[0]), r2=float(r2),
                slope_ci=[float(np.percentile(boots[c][:, 1], 2.5)), float(np.percentile(boots[c][:, 1], 97.5))],
                intercept_ci=[float(np.percentile(boots[c][:, 0], 2.5)), float(np.percentile(boots[c][:, 0], 97.5))],
                mean_dLE=float(x.dLE_mid.mean()), mean_dh=float(x.dh.mean()))
ds_ = boots["maize"][:, 1] - boots["soy"][:, 1]; di_ = boots["maize"][:, 0] - boots["soy"][:, 0]
T["slope_difference"] = [float(fits["maize"][1] - fits["soy"][1]), float(np.percentile(ds_, 2.5)), float(np.percentile(ds_, 97.5))]
T["intercept_difference"] = [float(fits["maize"][0] - fits["soy"][0]), float(np.percentile(di_, 2.5)), float(np.percentile(di_, 97.5))]
bp, r2p = ols(g.dLE_mid.values, g.dh.values); T["pooled"] = dict(slope=float(bp[1]), intercept=float(bp[0]), r2=float(r2p))
# decomposition of the crop difference in mean dh (day-weighted)
dmean = T["maize"]["mean_dh"] - T["soy"]["mean_dh"]; ddle = T["maize"]["mean_dLE"] - T["soy"]["mean_dLE"]
T["decomposition"] = dict(crop_difference_dh=float(dmean), explained_by_pooled_slope=float(bp[1] * ddle),
                          fraction_explained=float(bp[1] * ddle / dmean))
# alternative predictors and held-out-year prediction
g = g.dropna(subset=["dwth_int", "dwq_int"])
def loyo(cols, by_crop):
    pred = np.full(len(g), np.nan)
    for y in g.year.unique():
        tr, te = g[g.year != y], g[g.year == y]
        groups = (("maize", "soy") if by_crop else (None,))
        for c in groups:
            trc = tr if c is None else tr[tr.crop == c]; tec = te if c is None else te[te.crop == c]
            if not len(tec): continue
            X = np.column_stack([np.ones(len(trc))] + [trc[k] for k in cols]) if cols else np.ones((len(trc), 1))
            b = np.linalg.lstsq(X, trc.dh.values, rcond=None)[0]
            Xt = np.column_stack([np.ones(len(tec))] + [tec[k] for k in cols]) if cols else np.ones((len(tec), 1))
            pred[g.index.get_indexer(tec.index)] = Xt @ b
    e = g.dh.values - pred
    return dict(rmse=float(np.sqrt(np.nanmean(e ** 2))), r2=float(1 - np.nansum(e ** 2) / np.sum((g.dh - g.dh.mean()) ** 2)))
T["heldout_year_prediction"] = {
    "crop_means_only": loyo([], True), "midday_dLE_common_line": loyo(["dLE_mid"], False),
    "midday_dLE_crop_lines": loyo(["dLE_mid"], True), "daily_kinematic_fluxes_common": loyo(["dwth_int", "dwq_int"], False),
    "daily_kinematic_fluxes_crop": loyo(["dwth_int", "dwq_int"], True), "midday_dH_dLE_common": loyo(["dH_mid", "dLE_mid"], False)}
OUT["transfer"] = T

# ---------------- common-sounding replay ----------------
if os.path.exists(f"{W}/r1_replay.csv"):
    Q = pd.read_csv(f"{W}/r1_replay.csv")
    ok_ = np.ones(len(Q), bool)
    for s_ in ("Ne2", "Ne3"):
        for t_ in ("", "14"):
            ok_ &= Q[f"theta{t_}_{s_}"].between(280, 330) & Q[f"h{t_}_{s_}"].between(50, 5000) & Q[f"q{t_}_{s_}"].between(0.5, 40)
    SCREEN_REPLAY = int((~ok_).sum()); Q = Q[ok_].copy()
    for v in ("h", "q", "theta", "lcl", "margin", "LE_mid"):
        Q[f"d{v}"] = Q[f"{v}_Ne2"] - Q[f"{v}_Ne3"]
    Q["random"] = Q.kind.str.startswith("random")
    rp = {}
    for kind, sel in (("composite", Q.kind == "composite"), ("random", Q.random)):
        x = Q[sel]; o = {}
        for c in ("maize", "soy"):
            xc = x[x.crop == c]
            o[c] = {v: float(xc[v].mean()) for v in ("dh", "dq", "dtheta", "dlcl", "dmargin", "dLE_mid")}
            o[c]["frac_irrigated"] = float(xc.cross_Ne2.astype(bool).mean()); o[c]["frac_rainfed"] = float(xc.cross_Ne3.astype(bool).mean())
            o[c]["net_pp"] = float(100 * ((xc.cross_Ne2.astype(bool) & ~xc.cross_Ne3.astype(bool)).sum() - (~xc.cross_Ne2.astype(bool) & xc.cross_Ne3.astype(bool)).sum()) / len(xc))
            o[c]["n"] = int(len(xc))
        # bootstrap over soundings for the crop difference (paired by sounding)
        piv = x.groupby(["sounding", "crop"])[["dh", "dq", "dtheta", "dmargin"]].mean().unstack("crop").dropna()
        for v in ("dh", "dq", "dtheta", "dmargin"):
            dif = (piv[(v, "maize")] - piv[(v, "soy")]).values
            b = rng.choice(dif, (2000, len(dif))).mean(1)
            o[f"crop_difference_{v}"] = [float(dif.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]
        o["n_soundings"] = int(x.sounding.nunique())
        rp[kind] = o
    # transfer slope in the random-pairing replay
    x = Q[Q.random].dropna(subset=["dh", "dLE_mid"]); tr = {}
    for c in ("maize", "soy"):
        b, r2 = ols(x[x.crop == c].dLE_mid.values, x[x.crop == c].dh.values); tr[c] = dict(slope=float(b[1]), intercept=float(b[0]), r2=float(r2))
    rp["transfer_random"] = tr; rp["screened_out"] = SCREEN_REPLAY
    camp = OUT["contrasts_ri031"]
    rp["campaign_crop_difference_dh_daymean"] = camp["maize"]["dh_daymean"] - camp["soy"]["dh_daymean"]
    OUT["replay"] = rp

# ---------------- evaluation against two references ----------------
OBS = pd.read_csv(f"{V1}/validation_evening.csv")[["date", "h_obs", "theta_obs", "q_obs"]]
REF = pd.read_csv(f"{V1}/reference_test.csv")[["date", "th_snd", "th_tw", "q_snd", "q_tw"]]
e = base.merge(OBS, on="date").merge(REF, on="date", how="left")
e["h_mod"] = (e.h_Ne2 + e.h_Ne3) / 2; e["th_mod"] = (e.theta_Ne2 + e.theta_Ne3) / 2; e["q_mod"] = (e.q_Ne2 + e.q_Ne3) / 2
def st(a, b):
    m = np.isfinite(a) & np.isfinite(b); a, b = np.asarray(a)[m], np.asarray(b)[m]
    return dict(n=int(len(a)), bias=float(np.mean(a - b)), rmse=float(np.sqrt(np.mean((a - b) ** 2))), r=float(np.corrcoef(a, b)[0, 1]))
OUT["evaluation"] = {"n_days": int(len(e)), "n_years": int(e.year.nunique()),
                     "model_vs_sounding": {"theta": st(e.th_mod, e.theta_obs), "q": st(e.q_mod, e.q_obs), "h": st(e.h_mod, e.h_obs)},
                     "model_vs_tower": {"theta": st(e.th_mod, e.th_tw), "q": st(e.q_mod, e.q_tw)},
                     "sounding_vs_tower": {"theta": st(e.th_snd, e.th_tw), "q": st(e.q_snd, e.q_tw)}}
if os.path.exists(f"{W}/r1_calibration.csv"):
    Cg = pd.read_csv(f"{W}/r1_calibration.csv")
    Cg = Cg[Cg.theta.between(280, 330) & Cg.h.between(50, 5000) & Cg.q.between(0.5, 40)]
    cal = {}
    for (st_, b_, dv), x in Cg.groupby(["set", "beta", "divU"]):
        cal[f"{st_}|{b_}|{dv}"] = dict(n=int(len(x)), h_bias=float((x.h - x.h_obs).mean()), h_rmse=float(np.sqrt(((x.h - x.h_obs) ** 2).mean())),
                                      h_r=float(np.corrcoef(x.h, x.h_obs)[0, 1]), th_bias=float((x.theta - x.theta_obs).mean()),
                                      th_rmse=float(np.sqrt(((x.theta - x.theta_obs) ** 2).mean())), q_bias=float((x.q - x.q_obs).mean()))
    OUT["calibration"] = cal
# ---------------- added after review: saturation check, paired crossing times ----------------
P = pd.read_pickle(f"{W}/igra_profiles.pkl"); P = P[P.ri_crit == 0.31][["date", "Ps"]].copy(); P["date"] = P.date.astype(str)
bb = base.merge(P, on="date", how="left")
def rh(theta, qgkg, Ps):
    T = theta * (Ps / 1e5) ** (287.04 / 1004.7); q = qgkg / 1000.
    e = q * Ps / (0.622 + 0.378 * q); es = 611.2 * np.exp(17.67 * (T - 273.15) / (T - 29.65)); return e / es
sat = np.zeros(len(bb), bool); SAT = {}
for s_ in ("Ne2", "Ne3"):
    for t_ in ("", "14"):
        r_ = rh(bb[f"theta{t_}_{s_}"], bb[f"q{t_}_{s_}"], bb.Ps); bb[f"rh{t_}_{s_}"] = r_; sat |= (r_ > 1).values
for c in ("maize", "soy"):
    g = bb[bb.crop == c]
    SAT[c] = dict(days_any=int(sat[(bb.crop == c).values].sum()), irrigated_18=int((g.rh_Ne2 > 1).sum()), rainfed_18=int((g.rh_Ne3 > 1).sum()),
                  rh18_irrigated_p50_p95=[float(g.rh_Ne2.median()), float(g.rh_Ne2.quantile(.95))], rh18_rainfed_p50_p95=[float(g.rh_Ne3.median()), float(g.rh_Ne3.quantile(.95))])
uns = base[~sat].copy()
OUT["saturation"] = SAT
OUT["contrasts_ri031_unsaturated"] = contrasts(uns)
OUT["crossing_ri031_unsaturated"] = crossing(uns)
TC = {}
for c in ("maize", "soy"):
    g = base[(base.crop == c) & base.cross_Ne2 & base.cross_Ne3]
    dmin = 60 * (g.t_cross_Ne3 - g.t_cross_Ne2)
    TC[c] = dict(n_both=int(len(g)), median_min=float(dmin.median()), mean_min=float(dmin.mean()), frac_irrigated_first=float((dmin > 0).mean()))
    x = base[base.crop == c]
    TC[c]["frac_crossings_before_14_irrigated"] = float((x.t_cross_Ne2 < 14).sum() / x.cross_Ne2.sum())
    TC[c]["frac_crossings_before_14_rainfed"] = float((x.t_cross_Ne3 < 14).sum() / x.cross_Ne3.sum())
OUT["crossing_times_paired"] = TC
OUT["screened_out"] = SCREEN
json.dump(OUT, open(f"{R}/bl.json", "w"), indent=1, default=float)

# ---------------- console summary ----------------
c = OUT["contrasts_ri031"]
for cr in ("maize", "soy"):
    o = c[cr]; print("%-6s %dd/%dy  dh %+.0f [%+.0f,%+.0f] dq %+.2f [%+.2f,%+.2f] dth %+.2f [%+.2f,%+.2f] dLCL %+.0f [%+.0f,%+.0f] dmargin %+.0f [%+.0f,%+.0f]" % (
        cr, o["n_days"], o["n_years"], *o["dh"], *o["dq"], *o["dtheta"], *o["dlcl"], *o["dmargin"]))
for k in [k for k in c if k.startswith("interaction")]: print("  ", k, ["%.2f" % v for v in c[k]])
for cv in ("ri024", "ri039", "cu", "closure", "beta01", "beta03", "divU5", "noise_mean"):
    k = f"contrasts_{cv}" if cv != "noise_mean" else "contrasts_noise_mean"; o = OUT[k]
    print("%-9s maize dh %+.0f dq %+.2f dth %+.2f dmargin %+.0f | soy dh %+.0f dq %+.2f dth %+.2f dmargin %+.0f | int dh %+.0f [%+.0f,%+.0f]" % (
        cv, o["maize"]["dh"][0], o["maize"]["dq"][0], o["maize"]["dtheta"][0], o["maize"]["dmargin"][0], o["soy"]["dh"][0], o["soy"]["dq"][0],
        o["soy"]["dtheta"][0], o["soy"]["dmargin"][0], *o["interaction_dh"][:3]))
o = OUT["contrasts_ri031_noncrossing"]; print("non-crossing days: maize %d soy %d  int dh %+.0f [%+.0f,%+.0f]" % (o["maize"]["n_days"], o["soy"]["n_days"], *o["interaction_dh"][:3]))
for cv in ("ri031", "ri024", "ri039", "cu", "closure", "beta01", "beta03", "divU5", "noise1"):
    x = OUT[f"crossing_{cv}"]
    print("CROSS %-8s maize irr %.3f rain %.3f irr-only %d rain-only %d net %+.1f [%+.1f,%+.1f] | soy irr %.3f rain %.3f net %+.1f [%+.1f,%+.1f] | diff %+.1f [%+.1f,%+.1f]" % (
        cv, x["maize"]["frac_irrigated"], x["maize"]["frac_rainfed"], x["maize"]["irrigated_only"], x["maize"]["rainfed_only"], *x["maize"]["net_pp"],
        x["soy"]["frac_irrigated"], x["soy"]["frac_rainfed"], *x["soy"]["net_pp"], *x["crop_difference_net_pp"][:3]))
print("SCREENED", SCREEN)
print("TRANSFER", json.dumps({k: v for k, v in T.items() if k != "heldout_year_prediction"}, default=float)[:900])
print("HELDOUT", json.dumps(T["heldout_year_prediction"]))
print("SENS", json.dumps(sens)[:1500])
print("EVAL", json.dumps(OUT["evaluation"]))
if "replay" in OUT: print("REPLAY", json.dumps(OUT["replay"])[:1500])
