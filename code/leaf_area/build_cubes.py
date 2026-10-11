"""Parse ORNL MOD13Q1 site subsets (all bands) into npz cubes per site: red, NIR, EVI, NDVI, reliability, composite DOY, VI_Quality."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd, math, sys
B = MODIS + ""
import glob as _glob
# One folder per site (data/raw/modis/US-Ne1, US-Ne2, US-Ne3), each holding the ORNL subset JSON for that tower's grid.
F = {s: [f for f in sorted(_glob.glob(f"{B}/{s}/MOD13Q1*.json"))][0] for s in ("US-Ne1", "US-Ne2", "US-Ne3")}
TOWER = {"US-Ne1": (41.1651, -96.4766), "US-Ne2": (41.1649, -96.4701), "US-Ne3": (41.1797, -96.4397)}
KEEP = {"red": "250m_16_days_red_reflectance", "nir": "250m_16_days_NIR_reflectance", "evi": "250m_16_days_EVI", "ndvi": "250m_16_days_NDVI",
        "rel": "250m_16_days_pixel_reliability", "cdoy": "250m_16_days_composite_day_of_the_year", "viq": "250m_16_days_VI_Quality"}
R = 6371007.181
for s, f in F.items():
    J = json.load(open(f)); nr, nc, cs = J["nrows"], J["ncols"], J["cellsize"]; xll, yll = float(J["xllcorner"]), float(J["yllcorner"])
    dates = sorted(set(e["calendar_date"] for e in J["subset"])); di = {d: i for i, d in enumerate(dates)}
    cube = {k: np.full((len(dates), nr, nc), np.nan) for k in KEEP}
    inv = {v: k for k, v in KEEP.items()}
    for e in J["subset"]:
        k = inv.get(e["band"])
        if k: cube[k][di[e["calendar_date"]]] = np.array(e["data"], float).reshape(nr, nc)
    out = {}
    for t, (la, lo) in TOWER.items():
        x = R * math.radians(lo) * math.cos(math.radians(la)); y = R * math.radians(la)
        i, j = nr - 1 - int((y - yll) // cs), int((x - xll) // cs)
        out[t] = (i, j) if (0 <= i < nr and 0 <= j < nc) else None
    print(s, "grid", J["header"].split("/")[-2], "tower pixels:", out, "collection:", J["subset"][0].get("proc_date"))
    np.savez_compressed(RES_LAI + f"/cube_{s}.npz", dates=np.array(dates), xll=xll, yll=yll, cs=cs,
                        towers=json.dumps(out), **cube)
