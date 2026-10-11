"""R1 crop manifest. Labels come from documentary records; the flux-based LDA classifier is retained only
as a consistency check, never as a label source.
  2001-2016  documented  Nandan et al. (2022) / Suyker & Verma site records
  2019-2023  documented  Morris et al. (2024), Sensors 24:4094, Sect. 2.1 (CSP1/2/3 = US-Ne1/2/3):
             'At site CSP1, maize was grown in 2019, 2020, 2021, and 2023, whereas soybean was grown in 2022.'
             'At sites CSP2 and CSP3, maize and soybean were rotated annually, with maize sown in odd years.'
  2017-2018  rule        US-Ne2/US-Ne3 odd/even rotation, continuous with the documented record on both sides;
                         US-Ne1 continuous maize (documented through 2016 and again 2019-2021)
  2024       rule        US-Ne2/US-Ne3 odd/even rotation; US-Ne1 alternation after its documented 2022 switch
"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, os, numpy as np, pandas as pd
W = os.environ.get("MEAD_WORK", WORK + "")
MAIZE_N2 = {2001,2003,2005,2007,2009,2010,2011,2012,2013,2015}
MAIZE_N3 = {2001,2003,2005,2007,2009,2011,2013,2015}
MORRIS = {"US-Ne1": {2019:"maize",2020:"maize",2021:"maize",2022:"soy",2023:"maize"}}
for s in ("US-Ne2","US-Ne3"):
    MORRIS[s] = {y: ("maize" if y % 2 else "soy") for y in range(2019, 2024)}
def label(site, year):
    if year <= 2016:
        if site == "US-Ne1": return "maize", "documented", "Suyker and Verma (2008-2012); Nandan et al. (2022)"
        return ("maize" if year in (MAIZE_N2 if site == "US-Ne2" else MAIZE_N3) else "soy",
                "documented", "Nandan et al. (2022)")
    if 2019 <= year <= 2023:
        return MORRIS[site][year], "documented", "Morris et al. (2024)"
    if site == "US-Ne2" and year in (2017, 2018):   # AmeriFlux BADM canopy height: max 3.07 m (2017), 1.29 m (2018)
        return ("maize" if year == 2017 else "soy"), "documented", "AmeriFlux BADM canopy height"
    if site == "US-Ne1":
        return ("maize" if year <= 2018 else "soy"), "rule", ("continuous maize" if year <= 2018 else "alternation after 2022 switch")
    return ("maize" if year % 2 else "soy"), "rule", "odd/even rotation"

if __name__ == "__main__":
    F = pd.read_csv(f"{W}/crop_features.csv") if os.path.exists(f"{W}/crop_features.csv") else None
    rows = [dict(site=s, year=y, **dict(zip(("crop","source","basis"), label(s, y))))
            for y in range(2001, 2025) for s in ("US-Ne1","US-Ne2","US-Ne3")]
    T = pd.DataFrame(rows)
    T.to_csv(f"{W}/crop_manifest.csv", index=False)
    print(T.pivot(index="year", columns="site", values="crop").loc[2015:].to_string())
