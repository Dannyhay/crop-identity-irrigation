"""Documented-label sensitivity for the secondary analyses (review point 1): hot-day crop interaction,
demand response and boundary-layer contrasts restricted to pair-years whose crop is documented at both fields;
plus bulk conductance from closure-scaled fluxes (review point 7)."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd
from r1_common import *
d = load(); p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
docyrs = {c: crop_years("US-Ne2", "US-Ne3", c, "documented") for c in ("maize", "soy")}
out = {"documented_years": docyrs}
# hot days (ERA5 definition) on documented years
g = pd.DataFrame(dict(date=A.date.values, year=A.index.year, ta=A.TA_ERA.values, le2=A.LE_F_MDS.values, le3=B.LE_F_MDS.values,
                      a2=A.A.values, a3=B.A.values, h2=A.H_F_MDS.values, h3=B.H_F_MDS.values))
n = g.groupby("date").size(); g = g.groupby(["year", "date"]).mean().reset_index(); g = g[g.date.map(n) >= 3]
g["ef2"], g["ef3"] = g.le2 / g.a2, g.le3 / g.a3
g["crop"] = g.year.map({y: c for c in docyrs for y in docyrs[c]}); g = g.dropna(subset=["crop"])
g["hot"] = g.groupby("year").ta.transform(lambda v: v >= v.quantile(.9))
for f in ("2", "3"):
    for v in ("ef", "h", "le"):
        ch = {c: (g[(g.crop == c) & g.hot].groupby("year")[v + f].mean() - g[(g.crop == c) & ~g.hot].groupby("year")[v + f].mean()).dropna().values for c in ("maize", "soy")}
        out[f"hot_interaction_{v}{f}"] = boot_diff(ch["maize"], ch["soy"])
# bulk conductance with each field's fluxes scaled to 0.9 Rn (Bowen ratio preserved) per pair-year
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
def gs_scaled(x, k):
    y = x.copy(); y["A"] = x.A * k; y["LE_F_MDS"] = x.LE_F_MDS * k
    rs = (y.ra / y.gam) * ((y.s * y.A + y.rho * 1005 * y.vpd_kpa / y.ra) / y.LE_F_MDS - y.s - y.gam)
    rs = rs.where((y.LE_F_MDS >= 30) & (rs > 0) & (rs < 2000)); return (1000 / rs).median()
vals = {}
for c in ("maize", "soy"):
    vv = []
    for yy in used[c]:
        sa, sb = A[A.index.year == yy], B[B.index.year == yy]
        ok = sa.NETRAD.notna() & sb.NETRAD.notna(); sa, sb = sa[ok], sb[ok]
        ka = 0.9 * sa.NETRAD.sum() / sa.A.sum(); kb = 0.9 * sb.NETRAD.sum() / sb.A.sum()
        vv.append(gs_scaled(sa, ka) - gs_scaled(sb, kb))
    vals[c] = vv
out["gs_closure_scaled"] = {"maize": boot(vals["maize"]), "soy": boot(vals["soy"]), "interaction": boot_diff(vals["maize"], vals["soy"])}
# boundary layer on documented pair-years
D = pd.read_csv(f"{W}/r1_campaign.csv"); D = D[D.config == "ri031"]
ok = np.ones(len(D), bool)
for s_ in ("Ne2", "Ne3"):
    for t_ in ("", "14"): ok &= D[f"theta{t_}_{s_}"].between(280, 330) & D[f"h{t_}_{s_}"].between(50, 5000) & D[f"q{t_}_{s_}"].between(0.5, 40)
D = D[ok & (D.crop_src == "documented")].copy(); D["dh"] = D.h_Ne2 - D.h_Ne3
py = {c: D[D.crop == c].groupby("year").dh.mean().values for c in ("maize", "soy")}
out["bl_documented"] = {"n_days": {c: int((D.crop == c).sum()) for c in py}, "dh_maize": boot(py["maize"]), "dh_soy": boot(py["soy"]),
                        "interaction_dh": boot_diff(py["maize"], py["soy"])}
def net(x): return 100 * (((x.cross_Ne2) & (~x.cross_Ne3)).sum() - ((~x.cross_Ne2) & (x.cross_Ne3)).sum()) / len(x)
for c in ("maize", "soy"):
    x = D[D.crop == c].copy(); x["cross_Ne2"] = x.cross_Ne2.astype(bool); x["cross_Ne3"] = x.cross_Ne3.astype(bool)
    out["bl_documented"][f"net_cross_{c}"] = float(net(x))
jdump("documented_checks", out)
print(json.dumps(out, indent=0, default=float)[:2500])
