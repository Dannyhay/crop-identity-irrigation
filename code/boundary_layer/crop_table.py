"""R1: crop labels from the documentary manifest (see r1_crops.py). 'confident' = documented, or
rule-based AND agreeing with the flux classifier (crop_check.csv). The classifier never supplies a label."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, pandas as pd
W = os.environ.get("MEAD_WORK", WORK + "")
_T = pd.read_csv(f"{W}/crop_manifest.csv").set_index(["site","year"])
_C = pd.read_csv(f"{W}/crop_check.csv").set_index(["site","year"]) if os.path.exists(f"{W}/crop_check.csv") else None
def croplab(site, year):
    if (site, year) not in _T.index: return None, "missing", False
    r = _T.loc[(site, year)]
    if r.source == "documented": return r.crop, "documented", True
    ok = bool(_C is not None and (site, year) in _C.index and _C.loc[(site, year), "classifier"] == r.crop)
    return r.crop, "rule", ok
