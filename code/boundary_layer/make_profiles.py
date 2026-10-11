"""Morning (12 UTC) mixed-layer initial states at three Richardson thresholds -> igra_profiles.pkl"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import sys, os, pickle, datetime as dt, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import profiles
W = os.environ.get("MEAD_WORK", WORK)
recs = pickle.load(open(f"{W}/igra_soundings.pkl", "rb"))
rows = []
for r in recs:
    if r["nominal"] != 12: continue
    for ri in (0.24, 0.31, 0.39):
        p = profiles.profile(r, ri)                 # hmax=1500 m is right for morning profiles
        if p is None: continue
        p.update(date=dt.date(r["year"], r["month"], r["day"]), hour=r["hour"], reltime=r["reltime"])
        rows.append(p)
P = pd.DataFrame(rows); P.to_pickle(f"{W}/igra_profiles.pkl")
print("days with a usable morning profile at all three thresholds:", P.groupby("date").ri_crit.nunique().eq(3).sum())
