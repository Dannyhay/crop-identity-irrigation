"""Entrainment / subsidence grid against the evening (00 UTC) soundings with a held-out-year split.
Observed evening mixed-layer states are those diagnosed in v1 (bulk Richardson 0.31, depth ceiling 4000 m),
stored per date in validation_evening.csv; tower 2 m references in reference_test.csv. Training and held-out
metrics are reported separately. Model = mean of the two fields' 18 LST states."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, itertools, numpy as np, pandas as pd, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1_cases as C
W = os.environ.get("MEAD_WORK", WORK + ""); V1 = V1REF + ""
TEST_YEARS = {2005, 2013, 2021, 2006, 2016, 2024}
GRID = list(itertools.product([0.15, 0.20, 0.30, 0.40, 0.55], [0.0, 2e-6, 5e-6]))
P = pd.read_pickle(f"{W}/igra_profiles.pkl")
M = pd.read_csv(f"{W}/r1_manifest.csv", parse_dates=["date"])
OBS = pd.read_csv(f"{V1}/validation_evening.csv", parse_dates=["date"])[["date", "h_obs", "theta_obs", "q_obs"]]
MD = M[M.model_day].merge(OBS, on="date")
MD = MD[MD.date.dt.strftime("%Y-%m-%d") != "2004-07-25"]


def job(ds):
    d = pd.Timestamp(ds).date(); prof = P[(P.date == d) & (P.ri_crit == 0.31)].iloc[0].to_dict()
    f = {s: C.forcing(d, s)[:3] for s in ("US-Ne2", "US-Ne3")}; out = []
    for beta, divU in GRID:
        try:
            o = [C.run(prof, *f[s], params={"beta": beta, "divU": divU}) for s in f]
            out.append(dict(date=ds, beta=beta, divU=divU, h=np.mean([x.h.iloc[-1] for x in o]),
                            theta=np.mean([x.theta.iloc[-1] for x in o]), q=1000 * np.mean([x.q.iloc[-1] for x in o])))
        except Exception: pass
    return out


if __name__ == "__main__":
    with mp.Pool(2) as pool:
        res = pool.map(job, MD.date.dt.strftime("%Y-%m-%d").tolist(), chunksize=8)
    D = pd.DataFrame([r for rr in res for r in rr]); D["date"] = pd.to_datetime(D.date)
    D = D.merge(MD[["date", "year", "crop_Ne2", "h_obs", "theta_obs", "q_obs"]], on="date")
    D["set"] = np.where(D.year.isin(TEST_YEARS), "heldout", "train")
    D.to_csv(f"{W}/r1_calibration.csv", index=False)
    g = D.groupby(["set", "beta", "divU"]).apply(lambda x: pd.Series(dict(
        n=len(x), h_bias=(x.h - x.h_obs).mean(), h_rmse=np.sqrt(((x.h - x.h_obs) ** 2).mean()), h_r=np.corrcoef(x.h, x.h_obs)[0, 1],
        th_bias=(x.theta - x.theta_obs).mean(), q_bias=(x.q - x.q_obs).mean())), include_groups=False)
    print(g.round(3).to_string())
