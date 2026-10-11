"""Common-sounding replay: separates crop-specific surface forcing from the different atmospheric states sampled
in maize and soybean years. Every eligible clear-sky morning sounding (Ri 0.31) is combined with
  (a) the composite (hour-by-hour mean) irrigated and rainfed flux cycles of maize model days, and of soybean model days;
  (b) three randomly drawn maize-day flux pairs and three soybean-day flux pairs (actual paired days).
Because both crops' forcings meet the same soundings, any crop difference in the boundary-layer contrast is due
to the forcing alone."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, numpy as np, pandas as pd, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1_cases as C
from lcl import lcl_height
from r1_bl_runs import diag
W = os.environ.get("MEAD_WORK", WORK + "")
SITES = ("US-Ne2", "US-Ne3")
M = pd.read_csv(f"{W}/r1_manifest.csv", parse_dates=["date"])
P = pd.read_pickle(f"{W}/igra_profiles.pkl")
MD = M[M.model_day].copy(); MD = MD[MD.date.dt.strftime("%Y-%m-%d") != "2004-07-25"]
LIB = M[M.eligible].date.dt.date.tolist()
FORC = {}
for _, r in MD.iterrows():
    d = r.date.date(); FORC[d] = (r.crop_Ne2, {s: C.forcing(d, s)[:3] for s in SITES})
GRID = np.arange(6.5, 19.0, 1.0) + 6.0           # hourly midpoints 06:30..18:30 LST in UTC


def composite(crop):
    out = {}
    for s in SITES:
        W_, Q_ = [], []
        for d, (c, f) in FORC.items():
            if c != crop: continue
            h, wth, wq = f[s]
            W_.append(np.interp(GRID, h, wth)); Q_.append(np.interp(GRID, h, wq))
        out[s] = (GRID, np.mean(W_, 0), np.mean(Q_, 0))
    return out


COMP = {c: composite(c) for c in ("maize", "soy")}
DAYS = {c: [d for d, (cc, _) in FORC.items() if cc == c] for c in ("maize", "soy")}


def job(ds):
    d = pd.Timestamp(ds).date(); pr = P[(P.date == d) & (P.ri_crit == 0.31)]
    if not len(pr): return []
    prof = pr.iloc[0].to_dict(); rows = []
    rg = np.random.default_rng(int(ds.replace("-", "")))
    sets = [("composite", c, COMP[c], None) for c in ("maize", "soy")]
    for c in ("maize", "soy"):
        for k in range(3):
            fd = DAYS[c][rg.integers(0, len(DAYS[c]))]; sets.append((f"random{k}", c, FORC[fd][1], str(fd)))
    for kind, crop, f, fd in sets:
        rec = dict(sounding=ds, kind=kind, crop=crop, flux_day=fd)
        try:
            for s in SITES:
                o = C.run(prof, *f[s])
                for k_, v in diag(o, prof["Ps"]).items(): rec[f"{k_}_{s[3:]}"] = v
                h, wth, wq = f[s]; sel = (h - 6 >= 11) & (h - 6 <= 16)
                rec[f"LE_mid_{s[3:]}"] = float(np.mean(wq[sel]) * 1.15 * C.LV); rec[f"wth_int_{s[3:]}"] = float(np.mean(wth))
            rows.append(rec)
        except Exception:
            pass
    return rows


if __name__ == "__main__":
    with mp.Pool(2) as pool:
        res = pool.map(job, [str(d) for d in LIB], chunksize=8)
    D = pd.DataFrame([r for rr in res for r in rr]); D.to_csv(f"{W}/r1_replay.csv", index=False)
    print(D.groupby(["kind", "crop"]).size().to_string())
