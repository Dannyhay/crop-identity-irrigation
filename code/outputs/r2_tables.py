"""R1 LaTeX tables, generated only from results/surface.json, results/bl.json, results/bl_sample_flow.json
and work/crop_manifest.csv + crop_check.csv. Output: r1/tables/*.tex (\\input by the manuscript)."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, os, numpy as np, pandas as pd
R = RESULTS + ""; W = WORK + ""; T = TABLES + ""
os.makedirs(T, exist_ok=True)
S = json.load(open(f"{R}/surface.json")); B = json.load(open(f"{R}/bl.json")); F = json.load(open(f"{R}/bl_sample_flow.json"))


def fmt(x, d, sign=True):
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    if float(s) == 0: s = f"{0:.{d}f}"
    return s


def n(x, d=1, sign=True):
    if x is None or (isinstance(x, float) and np.isnan(x)): return "---"
    s = fmt(x, d, sign)
    return "$" + s.replace("-", "-") + "$"


def ci(lo, hi, d=1):
    if lo is None or np.isnan(lo): return ""
    return r"\ci{" + fmt(lo, d) + "}{" + fmt(hi, d) + "}"


def est(v, d=1):
    return f"{n(v[0], d)} {ci(v[1], v[2], d)}"


def same_sign(v, frac_gt0=True):
    """fraction of bootstrap replicates sharing the sign of the estimate; frac_gt0: stored fraction is P(>0) else P(<0)"""
    p = v[3]
    pg = p if frac_gt0 else 1 - p
    return pg if v[0] > 0 else 1 - pg


def write(name, s):
    open(f"{T}/{name}.tex", "w").write(s); print("wrote", name)


# ---------------- Table 1: sample flow ----------------
sf = F
rows = [("June--August days, 2001--2024", sf["jja_days_both_towers"]),
        ("measured $H$, $LE$ ($\\geq 6$ h) and soil water at both fields", sf["flux_soil_ok"]),
        ("near-clear-sky (midday transmissivity $>0.62$, s.d. $<0.14$)", sf["and_clear"]),
        ("usable 12\\,UTC sounding at all three $Ri_c$", sf["and_sounding"]),
        ("complete 06--18\\,LST flux forcing at both fields", sf["and_forcing_complete"]),
        ("crop-matched pair-years", sf["and_crop_matched"]),
        ("run without numerical failure", sf["and_crop_matched"] - 1),
        ("pass the physical-state screen, $Ri_c = 0.31$ (analysed)", B["contrasts_ri031"]["maize"]["n_days"] + B["contrasts_ri031"]["soy"]["n_days"])]
s = "\\begin{tabular}{lr}\n\\toprule\nSelection step & Days \\\\\n\\midrule\n"
for a, b in rows: s += f"{a} & " + f"{b:,}".replace(",", "\\,") + " \\\\\n"
c0 = B["contrasts_ri031"]
s += "\\midrule\n"
s += f"\\quad maize & {c0['maize']['n_days']} days, {c0['maize']['n_years']} summers \\\\\n"
s += f"\\quad soybean & {c0['soy']['n_days']} days, {c0['soy']['n_years']} summers \\\\\n"
s += f"\\quad with an evening sounding (evaluation) & {B['evaluation']['n_days']} days, {B['evaluation']['n_years']} summers \\\\\n"
s += f"\\quad with unsaturated mixed-layer base (sensitivity) & {B['contrasts_ri031_unsaturated']['maize']['n_days'] + B['contrasts_ri031_unsaturated']['soy']['n_days']} days \\\\\n"
s += f"\\quad with documented crop at both fields & {B and S['documented_checks']['bl_documented']['n_days']['maize'] + S['documented_checks']['bl_documented']['n_days']['soy']} days \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_flow", s)

# ---------------- Table 2: primary surface contrasts ----------------
t1 = S["table1"]; nm, ns = S["sample"]["n_maize"], S["sample"]["n_soy"]
ROWS = [("\\textit{Energy}", None, 0),
        ("Latent heat, $LE$ (W\\,m$^{-2}$)", "LE", 1), ("Sensible heat, $H$ (W\\,m$^{-2}$)", "H", 1),
        ("Net radiation, $R_n$ (W\\,m$^{-2}$)", "Rn", 1), ("Turbulent sum, $LE+H$ (W\\,m$^{-2}$)", "A", 1),
        ("Evaporative fraction, $LE/(LE+H)$", "EF", 3),
        ("\\textit{Surface exchange (per-year medians)}", None, 0),
        ("Bulk surface conductance (mm\\,s$^{-1}$)", "gs", 2), ("Decoupling coefficient $\\Omega$", "omega", 3),
        ("\\textit{Carbon}", None, 0),
        ("GPP, night-time partitioning ($\\mu$mol\\,m$^{-2}$\\,s$^{-1}$)", "GPP_NT", 2),
        ("GPP, daytime partitioning ($\\mu$mol\\,m$^{-2}$\\,s$^{-1}$)", "GPP_DT", 2),
        ("NEE, measured only ($\\mu$mol\\,m$^{-2}$\\,s$^{-1}$)", "NEE", 2),
        ("Water-use efficiency, GPP$_{\\mathrm{NT}}$/ET ($\\mu$mol\\,mmol$^{-1}$)", "WUE", 3),
        ("\\textit{Soil water}", None, 0),
        ("SWC 10\\,cm (percentage points)", "SWC10", 2), ("SWC 25\\,cm (percentage points)", "SWC25", 2),
        ("SWC 50\\,cm (percentage points)", "SWC50", 2), ("SWC 100\\,cm (percentage points)", "SWC100", 2),
        ("Storage 0--125\\,cm (mm)", "Sroot", 1),
        ("\\textit{Near-surface air}", None, 0),
        ("Vapour pressure deficit (hPa)", "VPD", 2), ("Air temperature (K)", "Ta", 2)]
s = "\\begin{tabular}{lccc}\n\\toprule\n"
s += f"Quantity & Maize ($n={nm}$) & Soybean ($n={ns}$) & Interaction ($f$) \\\\\n\\midrule\n"
for lab, k, d in ROWS:
    if k is None: s += f"\\multicolumn{{4}}{{l}}{{{lab}}} \\\\\n"; continue
    v = t1[k]; f = same_sign(v["interaction"])
    s += f"\\quad {lab} & {est(v['maize'], d)} & {est(v['soy'], d)} & {est(v['interaction'], d)} ({f:.3f}) \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_surface", s)

# ---------------- Table 3: robustness ----------------
t2 = S["table2"]; rb = S["robustness"]; cl = S["closure"]; wx = S["weather"]; bi = S["between_irrigated"]; ne = S["ne1_ne3"]
s = "\\begin{tabular}{lccccc}\n\\toprule\n"
s += "Sample or specification & $n$ maize & $n$ soybean & $\\Delta LE$ interaction (W\\,m$^{-2}$) & $\\Delta$EF interaction & $\\Delta$GPP$_{\\mathrm{NT}}$ interaction \\\\\n\\midrule\n"
s += "\\multicolumn{6}{l}{\\textit{Crop-label provenance (US-Ne2 $-$ US-Ne3)}} \\\\\n"
for key, lab in (("documented", "documented at both fields"), ("confident", "documented, or rule agreeing with flux classifier"), ("all", "all crop-matched pair-years (primary)")):
    v = t2[key]
    if key == "all": v = dict(v, LE=t1["LE"]["interaction"], EF=t1["EF"]["interaction"], GPP_NT=t1["GPP_NT"]["interaction"])
    s += f"\\quad {lab} & {v['n_maize']} & {v['n_soy']} & {est(v['LE'])} & {est(v['EF'], 3)} & {est(v['GPP_NT'], 2)} \\\\\n"
s += "\\multicolumn{6}{l}{\\textit{Sampling and timing}} \\\\\n"
s += f"\\quad leave one year out (range) & 10--11 & 9--10 & ${S['loyo']['LE_interaction_min']:+.1f}$ to ${S['loyo']['LE_interaction_max']:+.1f}$ & & \\\\\n"
s += f"\\quad mature canopy, July--August only & {nm} & {ns} & {est(rb['jul_aug']['interaction'])} & & \\\\\n"
for key, lab in (("2001_2012", "2001--2012"), ("2013_2024", "2013--2024")):
    v = rb[key]; s += f"\\quad {lab} & {v['n_maize']} & {v['n_soy']} & {est(v['interaction'])} & & \\\\\n"
s += "\\multicolumn{6}{l}{\\textit{Energy-balance closure (fluxes rescaled to $R_n - G$)}} \\\\\n"
for g in ("0.0", "0.1"):
    for key, lab in (("common", "common factor"), ("differential", "field-specific factor (Bowen ratio kept)"), ("le_residual", "residual assigned to $LE$")):
        v = cl[f"{key}_G{g}"]["interaction"]
        s += f"\\quad $G = {float(g):.1f}\\,R_n$, {lab} & {nm} & {ns} & {est(v)} & & \\\\\n"
cs_ = S["common_support"]
s += "\\multicolumn{6}{l}{\\textit{Common meteorological and phenological support}} \\\\\n"
s += f"\\quad standardised to pooled month $\\times$ ERA5 $T_a$ $\\times$ shortwave strata ({cs_['n_strata']} strata) & {nm} & {ns} & {est(cs_['interaction'])} & & \\\\\n"
s += "\\midrule\n\\multicolumn{6}{l}{\\textit{Comparisons involving the second irrigated field, maize years}} \\\\\n"
s += f"\\quad US-Ne1 $-$ US-Ne3, $\\Delta LE$ & {ne['maize']['n']} & & {est(ne['maize']['LE'])} & & \\\\\n"
s += f"\\quad US-Ne1 $-$ US-Ne2, $\\Delta LE$ (annual s.d. {bi['dLE_sd']:.1f}) & {bi['n']} & & {est(bi['dLE'])} & & \\\\\n"
cf = S["crop_by_field"]
s += "\\midrule\n\\multicolumn{6}{l}{\\textit{The same interaction read as a crop difference (maize years $-$ soybean years) at each field}} \\\\\n"
s += f"\\quad irrigated field (US-Ne2), $\\Delta LE$ & {nm} & {ns} & {est(cf['LE']['US-Ne2']['maize_minus_soy'])} & {est(cf['EF']['US-Ne2']['maize_minus_soy'], 3)} & {est(cf['GPP_NT']['US-Ne2']['maize_minus_soy'], 2)} \\\\\n"
s += f"\\quad rainfed field (US-Ne3), $\\Delta LE$ & {nm} & {ns} & {est(cf['LE']['US-Ne3']['maize_minus_soy'])} & {est(cf['EF']['US-Ne3']['maize_minus_soy'], 3)} & {est(cf['GPP_NT']['US-Ne3']['maize_minus_soy'], 2)} \\\\\n"
ar = cf["LE_amplification_ratio"]
s += f"\\quad ratio of the crop differences, irrigated / rainfed & & & {ar['point']:.1f} \\ci{{{ar['lo']:.1f}}}{{{ar['hi']:.1f}}} & & \\\\\n"
s += "\\midrule\n\\multicolumn{6}{l}{\\textit{Weather and rainfed-field state, maize years $-$ soybean years}} \\\\\n"
for key, lab, d in (("Ta_ERA", "ERA5 air temperature (K)", 2), ("VPD_ERA", "ERA5 vapour pressure deficit (hPa)", 2), ("SW_IN", "incoming shortwave (W\\,m$^{-2}$)", 1),
                    ("SWC10_rainfed", "rainfed SWC 10\\,cm (percentage points)", 2), ("Sroot_rainfed", "rainfed storage 0--125\\,cm (mm)", 1)):
    s += f"\\quad {lab} & {nm} & {ns} & {est(wx[key]['diff'], d)} & & \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_robust", s)

# ---------------- Table 4: demand response ----------------
vr = S["vpd_response"]; vs = S["vpd_specs"]
s = "\\begin{tabular}{llcccc}\n\\toprule\n"
s += "Field & Crop & $LE$ (W\\,m$^{-2}$\\,hPa$^{-1}$) & GPP$_{\\mathrm{NT}}$ & GPP$_{\\mathrm{DT}}$ & years / days / hours \\\\\n\\midrule\n"
for site, lab in (("US-Ne2", "US-Ne2 (irrigated)"), ("US-Ne3", "US-Ne3 (rainfed)")):
    for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
        L = vr[f"{site}|LE"][c]; GN = vr[f"{site}|GPP_NT"][c]; GD = vr[f"{site}|GPP_DT"][c]
        s += f"{lab if c == 'maize' else ''} & {cl_} & {n(L['b_vpd'], 2)} {ci(*L['ci'], 2)} & {n(GN['b_vpd'], 2)} {ci(*GN['ci'], 2)} & {n(GD['b_vpd'], 2)} {ci(*GD['ci'], 2)} & {L['n_years']} / {L['n_days']} / {L['n_hours']} \\\\\n"
    dL = vr[f"{site}|LE"]["soy_minus_maize"]; dN = vr[f"{site}|GPP_NT"]["soy_minus_maize"]; dD = vr[f"{site}|GPP_DT"]["soy_minus_maize"]
    s += f" & soybean $-$ maize & {est(dL, 2)} & {est(dN, 2)} & {est(dD, 2)} & \\\\\n"
    if site == "US-Ne2": s += "\\midrule\n"
s += "\\midrule\n\\multicolumn{2}{l}{\\textit{Specification (soybean $-$ maize, $LE$)}} & US-Ne2 & US-Ne3 & & \\\\\n"
s += f"\\multicolumn{{2}}{{l}}{{\\quad primary (above)}} & {est(vr['US-Ne2|LE']['soy_minus_maize'], 2)} & {est(vr['US-Ne3|LE']['soy_minus_maize'], 2)} & & \\\\\n"
for key, lab in (("pooled_interaction", "pooled model, crop $\\times$ VPD term"), ("june_august", "June--August"), ("all_days", "including wet days"),
                 ("swc10_covariate", "10\\,cm SWC instead of storage"), ("sw_only", "shortwave as only covariate"), ("era5_vpd", "ERA5 VPD instead of local VPD"), ("documented_labels", "documented crop years only")):
    s += f"\\multicolumn{{2}}{{l}}{{\\quad {lab}}} & {est(vs['US-Ne2|' + key]['diff'], 2)} & {est(vs['US-Ne3|' + key]['diff'], 2)} & & \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_demand", s)

# ---------------- Table 5: boundary layer ----------------
c = B["contrasts_ri031"]; x = B["crossing_ri031"]
s = "\\begin{tabular}{lcccccc}\n\\toprule\n"
s += " & $\\Delta h$ (m) & $\\Delta q$ (g\\,kg$^{-1}$) & $\\Delta\\theta$ (K) & $\\Delta$LCL (m) & $\\Delta(h-\\mathrm{LCL})$ (m) & net crossing (pp) \\\\\n\\midrule\n"
s += "\\multicolumn{7}{l}{\\textit{Primary configuration ($Ri_c = 0.31$, dry mixed layer), 18:00 LST}} \\\\\n"
for k, lab in (("maize", f"maize ({c['maize']['n_days']} d, {c['maize']['n_years']} yr)"), ("soy", f"soybean ({c['soy']['n_days']} d, {c['soy']['n_years']} yr)")):
    v = c[k]
    s += f"\\quad {lab} & {est(v['dh'], 0)} & {est(v['dq'], 2)} & {est(v['dtheta'], 2)} & {est(v['dlcl'], 0)} & {est(v['dmargin'], 0)} & {est(x[k]['net_pp'], 1)} \\\\\n"
s += f"\\quad maize $-$ soybean & {est(c['interaction_dh'], 0)} & {est(c['interaction_dq'], 2)} & {est(c['interaction_dtheta'], 2)} & {est(c['interaction_dlcl'], 0)} & {est(c['interaction_dmargin'], 0)} & {est(x['crop_difference_net_pp'], 1)} \\\\\n"
s += "\\midrule\n\\multicolumn{7}{l}{\\textit{Maize $-$ soybean difference under alternative configurations}} \\\\\n"
CF = [("ri024", "$Ri_c = 0.24$"), ("ri039", "$Ri_c = 0.39$"), ("beta01", "entrainment $\\beta = 0.1$"), ("beta03", "entrainment $\\beta = 0.3$"),
      ("divU5", "subsidence, $\\mathrm{div}\\,U = 5\\times10^{-6}$\\,s$^{-1}$"), ("closure", "fluxes scaled to close the energy balance"),
      ("noise_mean", "random flux error, mean of 3 members"), ("cu", "cumulus mass-flux scheme on"), ("ri031_unsaturated", "excluding days with a saturated mixed-layer base"), ("ri031_noncrossing", "days on which neither run crosses")]
for k, lab in CF:
    v = B[f"contrasts_{k}"]; xx = B.get(f"crossing_{k}")
    cr = est(xx["crop_difference_net_pp"], 1) if xx else "---"
    nd = v["maize"]["n_days"] + v["soy"]["n_days"]
    s += f"\\quad {lab} ({nd} d) & {est(v['interaction_dh'], 0)} & {est(v['interaction_dq'], 2)} & {est(v['interaction_dtheta'], 2)} & {est(v['interaction_dlcl'], 0)} & {est(v['interaction_dmargin'], 0)} & {cr} \\\\\n"
bd = S["documented_checks"]["bl_documented"]
s += f"\\quad documented crop years only ({bd['n_days']['maize'] + bd['n_days']['soy']} d) & {est(bd['interaction_dh'], 0)} & & & & & \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_abl", s)

# ---------------- Table 6: evaluation, calibration, sensitivity ----------------
ev = B["evaluation"]; cal = B["calibration"]; se = B["sensitivity"]
s = "\\begin{tabular}{llccc}\n\\toprule\n"
s += f"\\multicolumn{{5}}{{l}}{{\\textit{{(a) Evaluation, {ev['n_days']} days in {ev['n_years']} summers (mean of the two fields' runs, 18:00 LST)}}}} \\\\\n"
s += "Comparison & Quantity & Bias & RMSE & $r$ \\\\\n\\midrule\n"
for key, lab in (("model_vs_sounding", "model vs.\\ 00\\,UTC sounding"), ("model_vs_tower", "model vs.\\ tower air, 18:00 LST"), ("sounding_vs_tower", "sounding vs.\\ tower air")):
    for q, ql, d in (("theta", "$\\theta$ (K)", 2), ("q", "$q$ (g\\,kg$^{-1}$)", 2), ("h", "$h$ (m)", 0)):
        if q not in ev[key]: continue
        v = ev[key][q]
        s += f"{lab} & {ql} & {n(v['bias'], d)} & {n(v['rmse'], d, False)} & {n(v['r'], 2, False)} \\\\\n"
s += "\\midrule\n\\multicolumn{5}{l}{\\textit{(b) Entrainment--subsidence grid, $h$ against 00\\,UTC soundings (training / held-out years)}} \\\\\n"
s += "$\\beta$, $\\mathrm{div}\\,U$ (s$^{-1}$) & & bias (m) & RMSE (m) & $r$ \\\\\n"
s += f"\\multicolumn{{5}}{{l}}{{\\quad ({cal['train|0.2|0.0']['n']} training and {cal['heldout|0.2|0.0']['n']} held-out days)}} \\\\\n"
for b, dv in (("0.2", "0.0"), ("0.2", "5e-06"), ("0.3", "0.0"), ("0.4", "0.0"), ("0.55", "0.0"), ("0.55", "5e-06")):
    tr = cal[f"train|{b}|{dv}"]; ho = cal[f"heldout|{b}|{dv}"]
    dvl = "0" if float(dv) == 0 else f"{float(dv) * 1e6:.0f}$\\times10^{{-6}}$"
    s += f"{b}, {dvl} & & {n(tr['h_bias'], 0)} / {n(ho['h_bias'], 0)} & {tr['h_rmse']:.0f} / {ho['h_rmse']:.0f} & {tr['h_r']:.2f} / {ho['h_r']:.2f} \\\\\n"
s += "\\midrule\n\\multicolumn{5}{l}{\\textit{(c) Sensitivity relative to the primary configuration (paired over shared days, day-weighted means)}} \\\\\n"
s += "Configuration & & shift in $h$ at US-Ne2 (m) & shift in $\\Delta h$ (m) & shared days \\\\\n"
for k, lab in (("ri024", "$Ri_c = 0.24$"), ("ri039", "$Ri_c = 0.39$"), ("beta01", "$\\beta = 0.1$"), ("beta03", "$\\beta = 0.3$"), ("divU5", "$\\mathrm{div}\\,U = 5\\times10^{-6}$\\,s$^{-1}$"),
               ("closure", "closure-scaled fluxes"), ("cu", "cumulus scheme on"), ("noise1", "random flux error (member 1)")):
    v = se[k]
    s += f"{lab} & & {n(v['shift_h'], 0)} & {n(v['shift_dh'], 0)} & {v['n_days']} \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_eval", s)

# ---------------- Table A1: crop manifest ----------------
M = pd.read_csv(f"{W}/crop_manifest.csv"); CK = pd.read_csv(f"{W}/crop_check.csv").set_index(["site", "year"])
code = {"Nandan et al. (2022)": "N", "Suyker and Verma (2008-2012); Nandan et al. (2022)": "N", "Morris et al. (2024)": "M",
        "AmeriFlux BADM canopy height": "B", "odd/even rotation": "r", "continuous maize": "r", "alternation after 2022 switch": "r"}
s = "\\begin{tabular}{lccc|lccc}\n\\toprule\nYear & US-Ne1 & US-Ne2 & US-Ne3 & Year & US-Ne1 & US-Ne2 & US-Ne3 \\\\\n\\midrule\n"
def cell(site, y):
    r = M[(M.site == site) & (M.year == y)].iloc[0]
    t = ("M" if r.crop == "maize" else "S") + "$^{\\mathrm{" + code[r.basis] + "}}$"
    if (site, y) in CK.index and CK.loc[(site, y), "classifier"] != r.crop: t += "$^{\\times}$"
    return t
for i in range(12):
    y1, y2 = 2001 + i, 2013 + i
    s += f"{y1} & " + " & ".join(cell(st, y1) for st in ("US-Ne1", "US-Ne2", "US-Ne3")) + f" & {y2} & " + " & ".join(cell(st, y2) for st in ("US-Ne1", "US-Ne2", "US-Ne3")) + " \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_manifest", s)

# ---------------- Table: wetness classes (de-seasonalised), contrast, conductance and GPP per unit conductance ----------------
CT2 = S["conditional_deseasonalised"]; W_ = S["gpp_per_gc"]["by_wetness_class"]; CT = S["conditional"]
s = "\\begin{tabular}{llcccc}\n\\toprule\n"
s += "Quantity (irrigated $-$ rainfed) & Crop & Driest third & Middle third & Wettest third & All days \\\\\n\\midrule\n"
s += "\\multicolumn{6}{l}{\\textit{Daily midday latent heat contrast (W\\,m$^{-2}$), July--August, storage anomaly from the day-of-year climatology}} \\\\\n"
for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
    o = CT2[c]; ja = S["robustness"]["jul_aug"][c]
    s += f" & {cl_} & " + " & ".join(est(o[k]["dLE"]) + f" ({o[k]['n_days']} d)" for k in ("driest", "middle", "wettest")) + f" & {est(ja)} \\\\\n"
s += "\\multicolumn{6}{l}{\\textit{Same contrast with the within-summer anomaly of June--August days (earlier definition; wet days are mostly June)}} \\\\\n"
for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
    bins = {b["tercile"]: b for b in CT["bins"] if b["crop"] == c}
    s += f" & {cl_} & " + " & ".join(est(bins[t]["dLE"]) + f" ({bins[t]['n_days']} d)" for t in (0, 1, 2)) + f" & {est(t1['LE'][c])} \\\\\n"
s += "\\midrule\n\\multicolumn{6}{l}{\\textit{Apparent surface conductance $g_s$ (mm\\,s$^{-1}$, per-year medians), July--August}} \\\\\n"
for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
    s += f" & {cl_} & " + " & ".join(est(W_[k][f"gs|{c}"]["irr_minus_rain"], 2) for k in ("driest", "middle", "wettest")) + f" & {est(t1['gs'][c], 2)} \\\\\n"
s += "\\multicolumn{6}{l}{\\textit{GPP per unit apparent surface conductance, GPP$_{\\mathrm{NT}}/g_s$ ($\\mu$mol\\,mol$^{-1}$, per-year medians), July--August}} \\\\\n"
IW = S["gpp_per_gc"]["iwue_nt"]
for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
    s += f" & {cl_} & " + " & ".join(est(W_[k][f"iwue_nt|{c}"]["irr_minus_rain"]) for k in ("driest", "middle", "wettest")) + f" & {est(IW[c]['irr_minus_rain'])} \\\\\n"
s += f" & maize $-$ soybean & " + " & ".join(est(W_[k]["iwue_nt|interaction"]) for k in ("driest", "middle", "wettest")) + f" & {est(IW['interaction'])} \\\\\n"
s += "\\multicolumn{6}{l}{\\textit{Ratios irrigated / rainfed of the per-year medians (July--August)}} \\\\\n"
for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
    row = []
    for k in ("driest", "middle", "wettest"):
        g = W_[k][f"gs|{c}"]; p = W_[k][f"GPP_NT_VUT_REF|{c}"]
        row.append(f"$g_s$ {g['irrigated'][0]/g['rainfed'][0]:.2f}, GPP {p['irrigated'][0]/p['rainfed'][0]:.2f}")
    s += f" & {cl_} & " + " & ".join(row) + " & \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_wetness", s)

# ---------------- Table: compound hot x dry ----------------
CP = S["compound"]
def comp_block(key, title):
    cp = CP[key]; out = f"\\multicolumn{{7}}{{l}}{{\\textit{{{title}}}}} \\\\\n"
    for v, lab, d in (("dle", "$\\Delta LE$ (W\\,m$^{-2}$)", 1), ("dh", "$\\Delta H$ (W\\,m$^{-2}$)", 1), ("def", "$\\Delta$EF", 3), ("dta", "$\\Delta T_a$, rainfed $-$ irrigated (K)", 2)):
        for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
            o = cp[c][v]; r = o["reg"]
            out += f"\\quad {lab if c == 'maize' else ''} & {cl_} & " + " & ".join(est(o[k], d) for k in ("cool_wet", "cool_dry", "hot_wet", "hot_dry")) + f" & {est(r['synergy'], d)} \\\\\n"
    return out
s = "\\begin{tabular}{llccccc}\n\\toprule\n"
s += "Irrigated $-$ rainfed & Crop & Cool, wet & Cool, dry & Hot, wet & Hot, dry & Synergy \\\\\n\\midrule\n"
cp = CP["hot_top20pct_median_JA"]
s += "\\multicolumn{7}{l}{\\textit{Days per cell (maize / soybean)}} \\\\\n"
s += "\\quad & & " + " & ".join(f"{cp['maize']['n_days'][k]} / {cp['soy']['n_days'][k]}" for k in ("cool_wet", "cool_dry", "hot_wet", "hot_dry")) + " & \\\\\n"
s += comp_block("hot_top20pct_median_JA", "Primary: July--August, hot = warmest fifth of each summer's days, dry = de-seasonalised rainfed storage below the pooled median")
s += "\\midrule\n\\multicolumn{7}{l}{\\textit{Sensitivity of the $\\Delta LE$ synergy (W\\,m$^{-2}$)}} \\\\\n"
for key, lab in (("hot_top10pct_median_JA", "hot = warmest tenth"), ("hot_top20pct_tercile_JA", "dry/wet = lowest/highest tercile"), ("hot_top20pct_median_JJA", "June--August")):
    s += f"\\quad {lab} & maize / soybean & & & & & {est(CP[key]['maize']['dle']['reg']['synergy'])} / {est(CP[key]['soy']['dle']['reg']['synergy'])} \\\\\n"
ce = S["compound_extra"]
s += f"\\quad dry/wet from previous-day storage & maize / soybean & & & & & {est(ce['maize']['synergy_antecedent'])} / {est(ce['soy']['synergy_antecedent'])} \\\\\n"
s += f"\\quad leave one year out (range) & maize / soybean & & & & & ${ce['maize']['synergy_loyo_min']:+.1f}$ to ${ce['maize']['synergy_loyo_max']:+.1f}$ / ${ce['soy']['synergy_loyo_min']:+.1f}$ to ${ce['soy']['synergy_loyo_max']:+.1f}$ \\\\\n"
s += "\\multicolumn{7}{l}{\\textit{Support per cell: years / distinct heat or dryness episodes (maize; soybean)}} \\\\\n"
s += "\\quad & & " + " & ".join(f"{ce['maize']['cells'][k]['n_years']} / {ce['maize']['cells'][k]['n_episodes']}; {ce['soy']['cells'][k]['n_years']} / {ce['soy']['cells'][k]['n_episodes']}" for k in ("cool_wet", "cool_dry", "hot_wet", "hot_dry")) + " & \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_compound", s)

# ---------------- Supplementary: absolute storage by class ----------------
SB = S["storage_by_class"]
s = "\\begin{tabular}{llcccc}\n\\toprule\nCrop & Class & Rainfed storage (mm), 5th / 50th / 95th & Irrigated storage (mm), 5th / 50th / 95th & Days / years & August share \\\\\n\\midrule\n"
for c, cl_ in (("maize", "maize"), ("soy", "soybean")):
    for nm_ in ("driest", "middle", "wettest"):
        v = SB[f"{c}|{nm_}"]
        s += f"{cl_ if nm_ == 'driest' else ''} & {nm_} & {v['rainfed_storage_mm'][0]:.0f} / {v['rainfed_storage_mm'][1]:.0f} / {v['rainfed_storage_mm'][2]:.0f} & {v['irrigated_storage_mm'][0]:.0f} / {v['irrigated_storage_mm'][1]:.0f} / {v['irrigated_storage_mm'][2]:.0f} & {v['n_days']} / {v['n_years']} & {100 * v['frac_august']:.0f}\\,\\% \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_S2_storage", s)

# ---------------- Supplementary: configuration comparison on common dates ----------------
CD = B["sensitivity_commondate"]; EX = CD["excluded_by_config_and_crop"]
s = "\\begin{tabular}{lccccccc}\n\\toprule\nConfiguration & shared days & $\\Delta h$ maize (m) & $\\Delta q$ maize (g\\,kg$^{-1}$) & $\\Delta(h-\\mathrm{LCL})$ maize (m) & net crossing maize (pp) & $\\Delta h$, maize $-$ soybean (m) & screened out (maize / soybean) \\\\\n\\midrule\n"
s += f"primary ($Ri_c = 0.31$) & 576 & $-248$ & $+2.26$ & $+135$ & $+15.1$ & $-215$ & {EX['ri031']['maize']} / {EX['ri031']['soy']} \\\\\n"
for cv, lab in (("ri024", "$Ri_c = 0.24$"), ("ri039", "$Ri_c = 0.39$"), ("beta01", "$\\beta = 0.1$"), ("beta03", "$\\beta = 0.3$"), ("divU5", "subsidence $5\\times10^{-6}$\\,s$^{-1}$"), ("closure", "closure-scaled fluxes"), ("cu", "cumulus scheme on"), ("noise1", "flux error member 1"), ("noise2", "member 2"), ("noise3", "member 3")):
    o = CD[cv]; m = o["maize"]
    s += f"{lab} & {o['n_days']} & ${m['h'][0]:+.0f}$ (${m['h'][1]:+.0f}$) & ${m['q'][0]:+.2f}$ (${m['q'][1]:+.2f}$) & ${m['margin'][0]:+.0f}$ (${m['margin'][1]:+.0f}$) & ${m['net_cross'][0]:+.1f}$ (${m['net_cross'][1]:+.1f}$) & ${o['crop_difference']['h'][0]:+.0f}$ (${o['crop_difference']['h'][1]:+.0f}$) & {EX[cv]['maize']} / {EX[cv]['soy']} \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
write("tab_S3_commondate", s)
