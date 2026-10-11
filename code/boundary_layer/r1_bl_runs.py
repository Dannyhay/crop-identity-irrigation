"""R1 paired prescribed-flux campaign: every model day x configuration x field (US-Ne2, US-Ne3).
Configurations
  ri024, ri031, ri039     initialisation uncertainty (bulk Richardson threshold), dry mixed layer (sw_cu=False)
  cu                      cumulus mass-flux scheme on (van Stratum et al., 2014), Ri 0.31
  beta01, beta03, divU5   entrainment ratio 0.1 / 0.3, large-scale divergence 5e-6 s-1, Ri 0.31
  closure                 each field's H and LE scaled to 0.9 Rn (Bowen ratio preserved, G = 0.1 Rn), Ri 0.31
  noise1..3               H and LE perturbed hourly by N(0, ONEFlux random uncertainty), Ri 0.31
Output: one row per day x config with both fields' diagnostics."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, json, numpy as np, pandas as pd, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1_cases as C
from lcl import lcl_height
W = os.environ.get("MEAD_WORK", WORK + "")
SITES = ("US-Ne2", "US-Ne3")
CFG = {"ri024": (0.24, {}, None), "ri031": (0.31, {}, None), "ri039": (0.39, {}, None),
       "cu": (0.31, {"sw_cu": True}, None), "beta01": (0.31, {"beta": 0.1}, None), "beta03": (0.31, {"beta": 0.3}, None),
       "divU5": (0.31, {"divU": 5e-6}, None), "closure": (0.31, {}, "closure"),
       "noise1": (0.31, {}, 1), "noise2": (0.31, {}, 2), "noise3": (0.31, {}, 3)}


def closure_k(day, site):
    o = C.obs(site).reindex(pd.date_range(pd.Timestamp(day) + pd.Timedelta(hours=10), periods=6, freq="h"))
    ok = (o.H_QC == 0) & (o.LE_QC == 0) & o.NETRAD.notna()
    if ok.sum() < 3: return 1.0 / 0.75 * 0.9
    return float(0.9 * o.NETRAD[ok].sum() / (o.H[ok] + o.LE[ok]).sum())


def diag(o, Ps):
    z = lcl_height(o.theta.values, o.q.values, Ps); m = o.h.values - z
    lst = o.utc.values - 6.0
    i14 = int(np.argmin(np.abs(lst - 14.0)))
    cross = np.where(m > 0)[0]
    r = dict(h=o.h.iloc[-1], theta=o.theta.iloc[-1], q=1000 * o.q.iloc[-1], lcl=z[-1], margin=m[-1],
             cross=bool(len(cross)), t_cross=float(lst[cross[0]]) if len(cross) else np.nan, max_margin=float(m.max()),
             h14=o.h.values[i14], theta14=o.theta.values[i14], q14=1000 * o.q.values[i14], lcl14=z[i14], margin14=m[i14])
    if "ac" in o: r["ac_max"] = float(np.nanmax(o.ac.values))
    return r


def day_job(args):
    ds, prof_by_ri = args
    d = pd.Timestamp(ds).date(); out = []
    base = {s: C.forcing(d, s) for s in SITES}
    mid = {}
    for s in SITES:
        o = C.obs(s).reindex(pd.date_range(pd.Timestamp(d) + pd.Timedelta(hours=11), periods=5, freq="h"))
        mid[s] = dict(LE_mid=float(o.LE.where(o.LE_QC == 0).mean()), H_mid=float(o.H.where(o.H_QC == 0).mean()))
        h, wth, wq, ok, _ = base[s]
        mid[s].update(wth_int=float(np.mean(wth)), wq_int=float(np.mean(wq)))
    for name, (ri, params, mode) in CFG.items():
        prof = prof_by_ri.get(ri)
        if prof is None: continue
        rec = dict(date=ds, config=name, ri=ri)
        try:
            for s in SITES:
                if mode == "closure":
                    k = closure_k(d, s); h, wth, wq, ok, _ = C.forcing(d, s, scale=k); rec[f"k_{s[3:]}"] = k
                elif isinstance(mode, int):
                    rg = np.random.default_rng(1000 * mode + int(ds.replace("-", "")) % 100000)
                    h, wth, wq, ok, _ = C.forcing(d, s, noise=True, rng=rg)
                else:
                    h, wth, wq, ok, _ = base[s]
                o = C.run(prof, h, wth, wq, params)
                for k_, v in diag(o, prof["Ps"]).items(): rec[f"{k_}_{s[3:]}"] = v
                for k_, v in mid[s].items(): rec[f"{k_}_{s[3:]}"] = v
            out.append(rec)
        except Exception as e:
            pass
    return out


if __name__ == "__main__":
    M = pd.read_csv(f"{W}/r1_manifest.csv", parse_dates=["date"])
    P = pd.read_pickle(f"{W}/igra_profiles.pkl")
    E = M[M.model_day].sort_values("date")
    jobs = []
    for _, r in E.iterrows():
        d = r.date.date(); pr = P[P.date == d]
        jobs.append((str(d), {ri: pr[pr.ri_crit == ri].iloc[0].to_dict() for ri in (0.24, 0.31, 0.39) if (pr.ri_crit == ri).any()}))
    with mp.Pool(2) as pool:
        res = pool.map(day_job, jobs, chunksize=8)
    D = pd.DataFrame([r for rr in res for r in rr])
    D = D.merge(E[["date", "year", "crop_Ne2", "crop_src"]].assign(date=E.date.dt.strftime("%Y-%m-%d")).rename(columns={"crop_Ne2": "crop"}), on="date")
    D.to_csv(f"{W}/r1_campaign.csv", index=False)
    print(D.groupby("config").size().to_string())
