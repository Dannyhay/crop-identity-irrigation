"""Stream-parse IGRA v2 per-station data file -> per-sounding records.
Keeps only the years/months/hours requested. Format per IGRA v2 readme."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import gzip, pickle, sys, os
import numpy as np

MISS = {-9999, -8888}
def _i(s):
    s = s.strip()
    if not s: return None
    try: v = int(s)
    except ValueError: return None
    return None if v in MISS else v

def parse(path, years=range(2001, 2025), months=(6, 7, 8), hours=(0, 12), max_hour_slack=3):
    out = []
    op = gzip.open if path.endswith(".gz") else open
    keep = False
    with op(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                yr = _i(line[13:17]); mo = _i(line[18:20]); dy = _i(line[21:23])
                hr = _i(line[24:26]); rel = line[27:31].strip()
                nlev = _i(line[31:36])
                # hour 99 = missing; fall back on release time
                if hr is None or hr == 99:
                    hr = int(rel[:2]) if rel.isdigit() and len(rel) == 4 else None
                keep = (yr in years and mo in months and hr is not None
                        and any(abs(((hr - h + 12) % 24) - 12) <= max_hour_slack for h in hours)
                        and nlev and nlev >= 10)
                if keep:
                    nominal = min(hours, key=lambda h: abs(((hr - h + 12) % 24) - 12))
                    out.append(dict(year=yr, month=mo, day=dy, hour=hr, nominal=nominal,
                                    reltime=rel, nlev=nlev, p=[], z=[], T=[], rh=[], dpdp=[],
                                    wd=[], ws=[]))
                continue
            if not keep: continue
            r = out[-1]
            p = _i(line[9:15]); z = _i(line[16:21]); T = _i(line[22:27])
            rh = _i(line[28:33]); dd = _i(line[33:39]); wd = _i(line[39:45]); ws = _i(line[45:51])
            r["p"].append(p); r["z"].append(z); r["T"].append(T)
            r["rh"].append(rh); r["dpdp"].append(dd); r["wd"].append(wd); r["ws"].append(ws)
    # convert units: p Pa, z m, T tenths degC, rh tenths %, dpdp tenths degC, ws tenths m/s
    recs = []
    for r in out:
        n = len(r["p"])
        if n < 10: continue
        g = lambda k, s: np.array([np.nan if v is None else v * s for v in r[k]], float)
        recs.append(dict(year=r["year"], month=r["month"], day=r["day"], hour=r["hour"],
                         nominal=r["nominal"], reltime=r["reltime"],
                         p=g("p", 1.0), z=g("z", 1.0), T=g("T", 0.1), rh=g("rh", 0.1),
                         dpdp=g("dpdp", 0.1), wd=g("wd", 1.0), ws=g("ws", 0.1)))
    return recs

if __name__ == "__main__":
    src = sys.argv[1]; dst = sys.argv[2]
    recs = parse(src)
    with open(dst, "wb") as f: pickle.dump(recs, f)
    import collections
    c = collections.Counter((r["year"], r["nominal"]) for r in recs)
    print("soundings kept:", len(recs))
    for h in (0, 12):
        yrs = sorted({y for (y, hh) in c if hh == h})
        print("  nominal %02dZ: %d soundings across %d years (%s-%s)"
              % (h, sum(v for (y, hh), v in c.items() if hh == h), len(yrs),
                 min(yrs) if yrs else "-", max(yrs) if yrs else "-"))
