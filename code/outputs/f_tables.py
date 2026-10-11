"""Final-version tables beyond those of r2_tables.py: leaf-area table and dryness-gradient table (both supplementary)."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json; R = RESULTS + ""; T = TABLES + ""; S = json.load(open(f"{R}/surface.json"))
def _z(x, d): return 0.0 if round(x, d) == 0 else x          # print 0.0 as +0.0, never -0.0
def ci(v, d=1): return "%+.*f [%+.*f, %+.*f]" % (d, _z(v[0], d), d, _z(v[1], d), d, _z(v[2], d))
LA = S["leaf_area"]; rows = []
rows.append(r"\begin{tabular}{llrrrr}\toprule Year & Crop & Irrigated (US-Ne2) & Rainfed (US-Ne3) & Difference & Midday $\Delta LE$ (W\,m$^{-2}$)\\\midrule")
ex = {r["year"]: r for r in LA["per_year_extended"]}
for r in LA["per_year_table"]:
    y = int(r["year"]); rows.append("%d & %s & %.2f & %.2f & %+.2f & %s\\\\" % (y, "maize" if r["crop"] == "maize" else "soybean", r["US-Ne2"], r["US-Ne3"], r["d"], ("%+.1f" % ex[y]["dle"]) if y in ex and ex[y]["dle"] == ex[y]["dle"] else "--"))
m = LA["measured_JA"]; rows.append(r"\midrule Mean, maize years & & %.2f & %.2f & %+.2f & \\" % (m["maize"]["Ne2"], m["maize"]["Ne3"], m["maize"]["d"]))
rows.append(r"Mean, soybean years & & %.2f & %.2f & %+.2f & \\" % (m["soy"]["Ne2"], m["soy"]["Ne3"], m["soy"]["d"]))
E_ = LA["extended"]; c = LA["calibration"]
rows.append(r"\midrule \multicolumn{6}{l}{\textit{MODIS-calibrated green LAI, all crop-matched years with fluxes (%d maize, %d soybean)}}\\" % (LA["n_maize"], LA["n_soy"]))
rows.append(r"\multicolumn{2}{l}{Calibration, maize (leave-one-year-out)} & \multicolumn{4}{l}{RMSE %.2f, $R^2$ %.2f, $n = %d$ samples}\\" % (c["maize|lin"]["loyo_rmse"], c["maize|lin"]["loyo_r2"], c["maize|lin"]["n"]))
rows.append(r"\multicolumn{2}{l}{Calibration, soybean (leave-one-year-out)} & \multicolumn{4}{l}{RMSE %.2f, $R^2$ %.2f, $n = %d$ samples}\\" % (c["soy|lin"]["loyo_rmse"], c["soy|lin"]["loyo_r2"], c["soy|lin"]["n"]))
rows.append(r"\multicolumn{2}{l}{$\Delta$LAI, July--August, maize years} & \multicolumn{4}{l}{%s}\\" % ci(E_["dLAI maize"], 2))
rows.append(r"\multicolumn{2}{l}{$\Delta$LAI, July--August, soybean years} & \multicolumn{4}{l}{%s}\\" % ci(E_["dLAI soy"], 2))
rows.append(r"\multicolumn{2}{l}{Crop difference in $\Delta$LAI} & \multicolumn{4}{l}{%s}\\" % ci(E_["crop diff in dLAI"], 2))
rows.append(r"\multicolumn{2}{l}{Crop difference in $\Delta LE$, unadjusted} & \multicolumn{4}{l}{%s W\,m$^{-2}$}\\" % ci(E_["crop diff in dLE"], 1))
rows.append(r"\multicolumn{2}{l}{Crop difference in $\Delta LE$, given $\Delta$LAI (common slope)} & \multicolumn{4}{l}{%s W\,m$^{-2}$}\\" % ci(E_["crop diff in dLE | dLAI"], 1))
rows.append(r"\multicolumn{2}{l}{$\Delta LE$ per unit $\Delta$LAI, common slope} & \multicolumn{4}{l}{%s W\,m$^{-2}$ per m$^2$\,m$^{-2}$}\\" % ci(E_["dLE per unit dLAI (common)"], 1))
rows.append(r"\multicolumn{2}{l}{Slope within maize years / within soybean years} & \multicolumn{4}{l}{%s / %s}\\" % (ci(E_["slope maize"], 1), ci(E_["slope soy"], 1)))
rows.append(r"\bottomrule\end{tabular}"); open(f"{T}/tab_S_lai.tex", "w").write("\n".join(rows))
G = S["compound_gradient"]; rows = [r"\begin{tabular}{llrrrrr}\toprule Dryness cut & Crop & Synergy & Dryness effect & Heat effect & Hot--dry days (summers) & Largest share of one summer\\\midrule"]
for k, lab in (("median", "below median"), ("tercile", "driest third"), ("quintile", "driest fifth"), ("decile", "driest tenth")):
    for c in ("maize", "soy"):
        g = dict(G[k][c])
        if k == "median":  # primary run (Table S9 upper block) supplies the intervals, so the two blocks agree exactly
            r_ = S["compound"]["hot_top20pct_median_JA"][c]["dle"]["reg"]; g["synergy"], g["dry_main"], g["hot_main"] = r_["synergy"], r_["dry_effect"], r_["hot_effect"]
        rows.append("%s & %s & %s & %s & %s & %d (%d) & %.0f\\,\\%%\\\\" % (lab if c == "maize" else "", "maize" if c == "maize" else "soybean", ci(g["synergy"]), ci(g["dry_main"]), ci(g["hot_main"]), g["n_hotdry"], g["n_years_hotdry"], 100 * g["max_share_one_year_dry"]))
rows.append(r"\bottomrule\end{tabular}"); open(f"{T}/tab_S_gradient.tex", "w").write("\n".join(rows)); print("ok")
