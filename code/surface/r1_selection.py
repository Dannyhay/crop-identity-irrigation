"""Added after the verification pass: (1) how the 576 simulated days compare with all crop-matched June-August days
(review point 17); (2) calendar support of the hot days by crop (review point 10); (3) per-year NETRAD coverage.
Writes surface.json['selection'], ['hotdays_support'], ['netrad_coverage']."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np, pandas as pd
from r1_common import *

d = load(); p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
g = pd.DataFrame(dict(date=A.date.values, year=A.index.year, month=A.index.month, ta=A.TA_ERA.values, vpd=A.VPD_ERA.values, sw=A.SW_IN_F.values,
                      dle=(A.LE_F_MDS - B.LE_F_MDS).values, s3=B.Sroot.values))
n = g.groupby("date").size(); g = g.groupby(["year", "date"]).mean().reset_index(); g = g[g.date.map(n) >= 3]
g["crop"] = g.year.map({y: c for c in used for y in used[c]}); g = g.dropna(subset=["crop"])
D = pd.read_csv(f"{W}/r1_campaign.csv"); D = D[D.config == "ri031"]
ok = np.ones(len(D), bool)
for s_ in ("Ne2", "Ne3"):
    for t_ in ("", "14"): ok &= D[f"theta{t_}_{s_}"].between(280, 330) & D[f"h{t_}_{s_}"].between(50, 5000) & D[f"q{t_}_{s_}"].between(0.5, 40)
sim = set(pd.to_datetime(D[ok].date))
g["simulated"] = g.date.isin(sim)
SEL = {}
for c in ("maize", "soy"):
    x = g[g.crop == c]; SEL[c] = {}
    for v in ("dle", "ta", "vpd", "sw", "s3"):
        SEL[c][v] = {"all_days": float(x[v].mean()), "simulated": float(x[x.simulated][v].mean()), "n_all": int(len(x)), "n_simulated": int(x.simulated.sum())}
jdump("selection", SEL)
# hot-day calendar support (same definition as r1_surface_b: warmest tenth of each summer by ERA5 midday Ta)
g["hot"] = g.groupby("year").ta.transform(lambda v: v >= v.quantile(.9))
HS = {c: {str(m): float(((g.crop == c) & g.hot & (g.month == m)).sum() / ((g.crop == c) & g.hot).sum()) for m in (6, 7, 8)} for c in ("maize", "soy")}
jdump("hotdays_support", HS)
# NETRAD coverage per site-year (June-August hours)
NC = {}
for s in S:
    j = d[s][d[s].month.isin([6, 7, 8])]; cov = j.groupby("year").NETRAD.apply(lambda v: v.notna().mean())
    NC[s] = {"overall": float(j.NETRAD.notna().mean()), "min_year": float(cov.min()), "min_year_at": int(cov.idxmin())}
jdump("netrad_coverage", NC)
print(json.dumps({"selection": SEL, "hot": HS, "netrad": NC}, indent=0, default=float)[:2500])
