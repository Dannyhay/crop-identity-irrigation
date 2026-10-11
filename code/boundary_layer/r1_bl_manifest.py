"""R1 day manifest for the paired mixed-layer experiment, with the documentary crop record and the
stricter forcing-completeness rule of r1_cases.forcing. Writes the sample-flow counts used in the paper."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import manifest as M0            # day_quality(), solar() from v1 (unchanged screening)
import r1_cases as C
from crop_table import croplab
W = os.environ.get("MEAD_WORK", WORK + ""); R = os.environ.get("MEAD_RESULTS", RESULTS + "")
M0.W = W
P = pd.read_pickle(f"{W}/igra_profiles.pkl")
ok3 = P.groupby("date").ri_crit.nunique().eq(3); prof_days = set(ok3[ok3].index)
morning_soundings = int(P.date.nunique())
Q = M0.day_quality()
idx = sorted(set(Q["US-Ne2"].index) & set(Q["US-Ne3"].index))
rows = []
for dte in idx:
    a, b = Q["US-Ne2"].loc[dte], Q["US-Ne3"].loc[dte]
    kt = np.nanmean([a.kt, b.kt]); ktsd = np.nanmean([a.ktsd, b.ktsd])
    pair = bool((a.flux >= 6) & (b.flux >= 6) & (a.rad >= 7) & (b.rad >= 7) & (a.swc_n > 0) & (b.swc_n > 0))
    clear = bool((kt > 0.62) & (ktsd < 0.14))
    c2, s2, _ = croplab("US-Ne2", dte.year); c3, s3, _ = croplab("US-Ne3", dte.year)
    f_ok = False
    if pair and clear and dte in prof_days:
        f_ok = all(C.forcing(dte, s)[3] for s in ("US-Ne2", "US-Ne3"))
    rows.append(dict(date=dte, year=dte.year, flux_ok=pair, clear=clear, sounding=dte in prof_days,
                     forcing_ok=f_ok, crop_Ne2=c2, crop_Ne3=c3, crop_matched=(c2 == c3),
                     crop_src="documented" if (s2 == s3 == "documented") else "rule", kt=kt))
D = pd.DataFrame(rows)
D["eligible"] = D.flux_ok & D.clear & D.sounding
D["model_day"] = D.eligible & D.forcing_ok & D.crop_matched
D.to_csv(f"{W}/r1_manifest.csv", index=False)
E = D[D.model_day]
flow = {"jja_days_both_towers": int(len(D)), "morning_soundings_with_profile": morning_soundings,
        "flux_soil_ok": int(D.flux_ok.sum()), "and_clear": int((D.flux_ok & D.clear).sum()),
        "and_sounding": int(D.eligible.sum()), "and_forcing_complete": int((D.eligible & D.forcing_ok).sum()),
        "and_crop_matched": int(len(E)), "maize_days": int((E.crop_Ne2 == "maize").sum()), "soy_days": int((E.crop_Ne2 == "soy").sum()),
        "maize_years": int(E[E.crop_Ne2 == "maize"].year.nunique()), "soy_years": int(E[E.crop_Ne2 == "soy"].year.nunique()),
        "summers": int(E.year.nunique()), "documented_days": int((E.crop_src == "documented").sum()),
        "days_per_year": E.groupby("year").size().to_dict()}
os.makedirs(R, exist_ok=True); json.dump(flow, open(f"{R}/bl_sample_flow.json", "w"), indent=1, default=int)
print(json.dumps(flow, indent=1, default=int))
