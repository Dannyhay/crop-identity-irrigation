"""Cross-check: every headline number in the final manuscript text is regenerated here from the result files and
must appear verbatim in the .tex. Exit status 1 if any is missing."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, re, sys
R = RESULTS + ""
S = json.load(open(f"{R}/surface.json")); B = json.load(open(f"{R}/bl.json")); F = json.load(open(f"{R}/bl_sample_flow.json"))
TEX = open(sys.argv[1] if len(sys.argv) > 1 else MANUSCRIPT + "").read()
TEX = TEX.replace("$", "").replace("\\%", "%").replace("\\,", "").replace("{", "").replace("}", "")


def f(x, d, sign=False):
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s


def ab(x, d): return f(abs(x), d)


C = []  # (label, string expected in text)
t1 = S["table1"]
C += [("LE maize", f(t1["LE"]["maize"][0], 1, True)), ("LE maize lo", f(t1["LE"]["maize"][1], 1, True)), ("LE maize hi", f(t1["LE"]["maize"][2], 1, True)),
      ("LE soy", f(t1["LE"]["soy"][0], 1, True)), ("LE soy lo", f(t1["LE"]["soy"][1], 1)), ("LE soy hi", f(t1["LE"]["soy"][2], 1, True)),
      ("LE int", f(t1["LE"]["interaction"][0], 1, True)), ("LE int lo", f(t1["LE"]["interaction"][1], 1, True)), ("LE int hi", f(t1["LE"]["interaction"][2], 1, True)),
      ("H maize", f(t1["H"]["maize"][0], 1)), ("H soy", f(t1["H"]["soy"][0], 1)), ("H int", f(t1["H"]["interaction"][0], 1)),
      ("EF maize", f(t1["EF"]["maize"][0], 3, True)), ("EF soy", f(t1["EF"]["soy"][0], 3, True)), ("EF int", f(t1["EF"]["interaction"][0], 3, True)),
      ("Rn maize", f(t1["Rn"]["maize"][0], 1)), ("Rn soy", f(t1["Rn"]["soy"][0], 1)),
      ("gs maize", f(t1["gs"]["maize"][0], 1)), ("gs soy", f(t1["gs"]["soy"][0], 1)), ("gs int", f(t1["gs"]["interaction"][0], 1)),
      ("GPP maize", f(t1["GPP_NT"]["maize"][0], 2)), ("GPP int", f(t1["GPP_NT"]["interaction"][0], 2)), ("GPPDT int", f(t1["GPP_DT"]["interaction"][0], 2)),
      ("NEE int", f(t1["NEE"]["interaction"][0], 2)), ("WUE maize", f(t1["WUE"]["maize"][0], 3)),
      ("SWC10 maize", f(t1["SWC10"]["maize"][0], 2)), ("SWC10 soy", f(t1["SWC10"]["soy"][0], 2)), ("SWC10 int", f(t1["SWC10"]["interaction"][0], 1)),
      ("Sroot maize", f(t1["Sroot"]["maize"][0], 0)), ("Sroot soy", f(t1["Sroot"]["soy"][0], 0)), ("Sroot int", f(t1["Sroot"]["interaction"][0], 0)),
      ("VPD maize", f(abs(t1["VPD"]["maize"][0]), 2)), ("VPD soy", f(t1["VPD"]["soy"][0], 2)), ("Ta maize", f(abs(t1["Ta"]["maize"][0]), 2)), ("Ta soy", f(abs(t1["Ta"]["soy"][0]), 2))]
t2 = S["table2"]
C += [("doc LE", f(t2["documented"]["LE"][0], 1)), ("conf LE", f(t2["confident"]["LE"][0], 1)),
      ("loyo min", f(S["loyo"]["LE_interaction_min"], 1)), ("loyo max", f(S["loyo"]["LE_interaction_max"], 1)),
      ("julaug", f(S["robustness"]["jul_aug"]["interaction"][0], 1)), ("ep1", f(S["robustness"]["2001_2012"]["interaction"][0], 1)),
      ("ep2", f(S["robustness"]["2013_2024"]["interaction"][0], 1)), ("trend m", f(S["robustness"]["trend_maize"][0], 1)), ("trend s", f(S["robustness"]["trend_soy"][0], 1))]
cl = S["closure"]; vals = [cl[k]["interaction"][0] for k in cl if k != "closure_ratio_midday"]
C += [("closure min", f(min(vals), 1)), ("closure max", f(max(vals), 1))]
cr = cl["closure_ratio_midday"].values(); C += [("closure ratio", f"{min(cr):.2f}--{max(cr):.2f}")]
w = S["weather"]; C += [("Ta_ERA", f(w["Ta_ERA"]["diff"][0], 2)), ("VPD_ERA", f(w["VPD_ERA"]["diff"][0], 2)), ("SW", f(w["SW_IN"]["diff"][0], 1)),
                        ("SWC10 rain", f(w["SWC10_rainfed"]["diff"][0], 1)), ("Sroot rain", f(w["Sroot_rainfed"]["diff"][0], 1)),
                        ("P ratio", f"{round(100 * (1 - w['P_ERA_JJA_relative']['maize_over_soy_ratio']))}%")]
ne = S["ne1_ne3"]["maize"]; bi = S["between_irrigated"]
C += [("ne1ne3", f(ne["LE"][0], 1)), ("ne1ne3 EF", f(ne["EF"][0], 3)), ("bi mean", f(bi["dLE"][0], 1)), ("bi sd", f(bi["dLE_sd"], 1)),
      ("bi abs", f(bi["dLE_absmean"], 1)), ("bi diff", f(bi["irrig_rainfed_maize_minus_irrig_irrig"][0], 1))]
sr = S["storage_ratio"]; C += [("ratio", f(sr["point"], 1))]
ir = S["irrigation_records"]; C += [("ir21", f(ir["Ne2_2021_maize_dLE"], 1)), ("ir22", f(ir["Ne2_2022_soy_dLE"], 1))]
cd = S["conductance"]["gs"]; C += [("aero", f(cd["pm_aero_substitution_soy_dLE_change"][0], 1)), ("phys", f(cd["pm_physiological_substitution_soy_dLE_change"][0], 1)),
                                   ("gs closure", f(S["documented_checks"]["gs_closure_scaled"]["interaction"][0], 1)), ("gs rain", f(cd["rain_screened"]["interaction"][0], 1))]
vr = S["vpd_response"]
C += [("ne2 maize b", f(vr["US-Ne2|LE"]["maize"]["b_vpd"], 1)), ("ne2 soy b", f(vr["US-Ne2|LE"]["soy"]["b_vpd"], 1)), ("ne2 diff", f(vr["US-Ne2|LE"]["soy_minus_maize"][0], 1)),
      ("ne3 maize b", f(vr["US-Ne3|LE"]["maize"]["b_vpd"], 1)), ("ne3 soy b", f(vr["US-Ne3|LE"]["soy"]["b_vpd"], 1)), ("ne3 diff", f(vr["US-Ne3|LE"]["soy_minus_maize"][0], 1)),
      ("gppnt ne3", f(vr["US-Ne3|GPP_NT"]["soy_minus_maize"][0], 2)), ("gppdt ne3", f(vr["US-Ne3|GPP_DT"]["soy_minus_maize"][0], 2))]
vs = S["vpd_specs"]; v2 = [vs[k]["diff"][0] for k in vs if k.startswith("US-Ne2") and "primary" not in k and "era5" not in k]
v3 = [vs[k]["diff"][0] for k in vs if k.startswith("US-Ne3") and "primary" not in k]
C += [("ne2 spec range", f"{f(max(v2), 1)} to {f(min(v2), 1)}"), ("ne2 era5", f(vs["US-Ne2|era5_vpd"]["diff"][0], 1, True)),
      ("ne3 spec range", f"{f(max(v3), 1)} to {f(min(v3), 1)}")]
co = S["conditional"]; bins = {(b["crop"], b["tercile"]): b["dLE"] for b in co["bins"]}
C += [("cond m", f(co["maize|rainfed_storage_mm"]["slope"], 2)), ("cond s", f(co["soy|rainfed_storage_mm"]["slope"], 2)),
      ("cond diff", f(co["diff|rainfed_storage_mm"][0], 2, True))] + [(f"bin {k}", f(v[0], 1)) for k, v in bins.items()]
dp = S["depletion"]
C += [("dep ne2 25", f(dp["US-Ne2|25cm"]["maize_minus_soy"][0], 2, True)), ("dep ne2 25 adj", f(dp["US-Ne2|25cm"]["maize_effect_at_common_initial"][0], 2, True)),
      ("dep ne3 10", f(dp["US-Ne3|10cm"]["maize_minus_soy"][0], 2, True)), ("dep ne3 25", f(dp["US-Ne3|25cm"]["maize_minus_soy"][0], 2, True))]
di = S["diurnal"]; C += [("peak", f(di["maize"]["peak"], 1)), ("daylight", f(di["maize"]["daylight_mean"], 1)), ("soy peak", f(di["soy"]["peak"], 1))]
H = S["hotdays"]["era5"]
C += [("hot n m", str(H["criteria"]["maize"]["n_hot_days"])), ("hot n s", str(H["criteria"]["soy"]["n_hot_days"])),
      ("ef2", f(H["maize"]["ef2_change"][0], 2, True)), ("ef3", f(H["maize"]["ef3_change"][0], 2, True)),
      ("h2", f(abs(H["maize"]["h2_change"][0]), 0)), ("h3", f(abs(H["maize"]["h3_change"][0]), 0)),
      ("h2 hot", f(abs(H["maize"]["h2_hot"]), 0)), ("h2 normal", f(H["maize"]["h2_normal"], 0)), ("frac", f"{round(100 * H['maize']['frac_hot_irrigated_EF_gt1'])}"),
      ("soy ef2", f(H["soy"]["ef2_change"][0], 2, True)), ("soy ef3", f(H["soy"]["ef3_change"][0], 2, True)),
      ("int le3", f(H["interaction_le3"][0], 0)), ("int ef2", f(H["interaction_ef2"][0], 2)), ("int h2", f(H["interaction_h2"][0], 0)), ("int h3", f(H["interaction_h3"][0], 0)),
      ("s3 hot", f(abs(H["maize"]["s3_change"][0]), 0)), ("dTa m", f(H["maize"]["dTa_change_hot_minus_normal"][0], 2, True)),
      ("dTa s", f(H["soy"]["dTa_change_hot_minus_normal"][0], 2, True)), ("dTa int", f(H["interaction_dTa_change"][0], 2, True))]
c = B["contrasts_ri031"]; x = B["crossing_ri031"]
C += [("dh m", f(abs(c["maize"]["dh"][0]), 0)), ("dq m", f(c["maize"]["dq"][0], 2)), ("dth m", f(abs(c["maize"]["dtheta"][0]), 2)),
      ("dh s", f(c["soy"]["dh"][0], 0)), ("dq s", f(c["soy"]["dq"][0], 2, True)), ("dth s", f(c["soy"]["dtheta"][0], 2)),
      ("int dh", f(c["interaction_dh"][0], 0)), ("int dq", f(c["interaction_dq"][0], 2, True)), ("int dth", f(c["interaction_dtheta"][0], 2)),
      ("dlcl m", f(abs(c["maize"]["dlcl"][0]), 0)), ("margin m", f(c["maize"]["dmargin"][0], 0)), ("margin s", f(c["soy"]["dmargin"][0], 0, True)),
      ("int margin", f(c["interaction_dmargin"][0], 0, True)), ("net m", f(x["maize"]["net_pp"][0], 1, True)), ("net s", f(x["soy"]["net_pp"][0], 1, True)),
      ("net diff", f(x["crop_difference_net_pp"][0], 1, True)), ("irr only", str(x["maize"]["irrigated_only"])), ("rain only", str(x["maize"]["rainfed_only"])),
      ("frac irr", f"{round(100 * x['maize']['frac_irrigated'])}"), ("frac rain", f"{round(100 * x['maize']['frac_rainfed'])}"),
      ("n days m", str(c["maize"]["n_days"])), ("n days s", str(c["soy"]["n_days"])), ("n analysed", str(c["maize"]["n_days"] + c["soy"]["n_days"])),
      ("flow", str(F["and_crop_matched"]))]
ints = [B[f"contrasts_{k}"]["interaction_dh"][0] for k in ("ri024", "ri039", "beta01", "beta03", "divU5", "closure", "noise_mean", "cu")]
nets = [B[f"crossing_{k}"]["maize"]["net_pp"][0] for k in ("ri024", "ri039", "cu", "closure", "beta01", "beta03", "divU5", "noise1", "noise2", "noise3")]
nc = B["contrasts_ri031_noncrossing"]
C += [("int range", f"{f(max(ints), 0)} to {f(min(ints), 0)}"), ("net min", f(min(nets), 1, True)), ("net max", f(max(nets), 1, True)),
      ("noncross", f(nc["interaction_dh"][0], 0)), ("noncross n", str(nc["maize"]["n_days"] + nc["soy"]["n_days"])),
      ("cu margin", f(B["contrasts_cu"]["maize"]["dmargin"][0], 0)), ("cu int margin", f(B["contrasts_cu"]["interaction_dmargin"][0], 0)),
      ("doc bl", f(S["documented_checks"]["bl_documented"]["interaction_dh"][0], 0))]
ev = B["evaluation"]
C += [("ev th", f(abs(ev["model_vs_sounding"]["theta"]["bias"]), 2)), ("ev q", f(ev["model_vs_sounding"]["q"]["bias"], 2)), ("ev h", f(abs(ev["model_vs_sounding"]["h"]["bias"]), 0)),
      ("ev tw th", f(abs(ev["model_vs_tower"]["theta"]["bias"]), 2)), ("ev tw q", f(ev["model_vs_tower"]["q"]["bias"], 2)),
      ("snd tw th", f(ev["sounding_vs_tower"]["theta"]["bias"], 2)), ("snd tw q", f(abs(ev["sounding_vs_tower"]["q"]["bias"]), 2)), ("ev n", str(ev["n_days"]))]
cal = B["calibration"]
C += [("cal tr", f(cal["train|0.2|0.0"]["h_bias"], 0)), ("cal ho", f(cal["heldout|0.2|0.0"]["h_bias"], 0)), ("cal b4 tr", f(cal["train|0.4|0.0"]["h_bias"], 0, True)),
      ("cal b4 ho", f(cal["heldout|0.4|0.0"]["h_bias"], 0, True))]
se = B["sensitivity"]; sh = [se[k]["shift_h"] for k in se]; sd = [se[k]["shift_dh"] for k in se]
C += [("abs shift min", f(min(sh), 0)), ("abs shift max", f(max(sh), 0, True)), ("dh shift min", f(min(sd), 0)), ("dh shift max", f(max(sd), 0, True))]
rp = B["replay"]; tr = B["transfer"]
C += [("rp comp", f(rp["composite"]["crop_difference_dh"][0], 0)), ("rp rand", f(rp["random"]["crop_difference_dh"][0], 0)), ("rp camp", f(rp["campaign_crop_difference_dh_daymean"], 0)),
      ("rp n", str(rp["composite"]["n_soundings"])), ("slope m", f(tr["maize"]["slope"], 2)), ("slope s", f(tr["soy"]["slope"], 2)),
      ("slope diff", f(tr["slope_difference"][0], 2, True)), ("icpt diff", f(tr["intercept_difference"][0], 0)), ("pooled", f(tr["pooled"]["slope"], 2)),
      ("expl", f(abs(tr["decomposition"]["explained_by_pooled_slope"]), 0)), ("frac expl", f"{round(100 * tr['decomposition']['fraction_explained'])}"),
      ("r2 m", f"{round(100 * tr['maize']['r2'])}"), ("r2 s", f"{round(100 * tr['soy']['r2'])}"),
      ("ho means", f(tr["heldout_year_prediction"]["crop_means_only"]["r2"], 2)), ("ho dle", f(tr["heldout_year_prediction"]["midday_dLE_common_line"]["r2"], 2)),
      ("ho dle crop", f(tr["heldout_year_prediction"]["midday_dLE_crop_lines"]["r2"], 2)), ("ho kin", f(tr["heldout_year_prediction"]["daily_kinematic_fluxes_common"]["r2"], 2)),
      ("mean dle m", f(tr["maize"]["mean_dLE"], 1)), ("mean dle s", f(tr["soy"]["mean_dLE"], 1))]
u = B["contrasts_ri031_unsaturated"]; xu = B["crossing_ri031_unsaturated"]; sat = B["saturation"]; tc = B["crossing_times_paired"]
C += [("uns dh", f(u["maize"]["dh"][0], 0)), ("uns dq", f(u["maize"]["dq"][0], 2, True)), ("uns dth", f(u["maize"]["dtheta"][0], 2)), ("uns margin", f(u["maize"]["dmargin"][0], 0, True)),
      ("uns net", f(xu["maize"]["net_pp"][0], 1, True)), ("uns int dh", f(u["interaction_dh"][0], 0)), ("uns int margin", f(u["interaction_dmargin"][0], 0, True)),
      ("uns n", str(u["maize"]["n_days"] + u["soy"]["n_days"])), ("sat irr m", str(sat["maize"]["irrigated_18"])), ("sat rain m", str(sat["maize"]["rainfed_18"])),
      ("sat irr s", str(sat["soy"]["irrigated_18"])), ("sat rain s", str(sat["soy"]["rainfed_18"])), ("sat days", str(sat["maize"]["days_any"] + sat["soy"]["days_any"])),
      ("tc n", str(tc["maize"]["n_both"])), ("tc med", f(tc["maize"]["median_min"], 0)), ("tc first", f"{round(100 * tc['maize']['frac_irrigated_first'])}"),
      ("tc b14 irr", f"{round(100 * tc['maize']['frac_crossings_before_14_irrigated'])}"), ("tc b14 rain", f"{round(100 * tc['maize']['frac_crossings_before_14_rainfed'])}"),
      ("sel m all", f(S["selection"]["maize"]["dle"]["all_days"], 1)), ("sel m sim", f(S["selection"]["maize"]["dle"]["simulated"], 1)),
      ("netrad min", f"{int(100 * min(v['min_year'] for v in S['netrad_coverage'].values()))}"),
      ("hot june s", f"{round(100 * S['hotdays_support']['soy']['6'])}"), ("hot june m", f"{round(100 * S['hotdays_support']['maize']['6'])}"),
      ("ho dhle", f(tr["heldout_year_prediction"]["midday_dH_dLE_common"]["r2"], 2)), ("cu dmargin m", f(B["contrasts_cu"]["maize"]["dmargin"][0], 0))]

# ---------------- R2 additions ----------------
cf = S["crop_by_field"]; ar = cf["LE_amplification_ratio"]
C += [("cropdiff irr", f(cf["LE"]["US-Ne2"]["maize_minus_soy"][0], 1, True)), ("cropdiff irr lo", f(cf["LE"]["US-Ne2"]["maize_minus_soy"][1], 1, True)), ("cropdiff irr hi", f(cf["LE"]["US-Ne2"]["maize_minus_soy"][2], 1, True)),
      ("cropdiff rain", f(cf["LE"]["US-Ne3"]["maize_minus_soy"][0], 1, True)), ("cropdiff rain lo", f(cf["LE"]["US-Ne3"]["maize_minus_soy"][1], 1, True)), ("cropdiff rain hi", f(cf["LE"]["US-Ne3"]["maize_minus_soy"][2], 1, True)),
      ("ampl", f(ar["point"], 1)), ("ampl lo", f(ar["lo"], 1)), ("ampl hi", f(ar["hi"], 1)),
      ("cropdiff H irr", f(cf["H"]["US-Ne2"]["maize_minus_soy"][0], 1)), ("cropdiff H rain", f(cf["H"]["US-Ne3"]["maize_minus_soy"][0], 1)),
      ("cropdiff EF irr", f(cf["EF"]["US-Ne2"]["maize_minus_soy"][0], 3, True)), ("cropdiff EF rain", f(cf["EF"]["US-Ne3"]["maize_minus_soy"][0], 3, True)),
      ("cropdiff Rn irr", f(cf["Rn"]["US-Ne2"]["maize_minus_soy"][0], 1, True)), ("cropdiff Rn rain", f(cf["Rn"]["US-Ne3"]["maize_minus_soy"][0], 1, True))]
iw = S["gpp_per_gc"]["iwue_nt"]; W_ = S["gpp_per_gc"]["by_wetness_class"]
C += [("iwue maize d", f(abs(iw["maize"]["irr_minus_rain"][0]), 1)), ("iwue maize lo", f(abs(iw["maize"]["irr_minus_rain"][2]), 1)), ("iwue maize hi", f(abs(iw["maize"]["irr_minus_rain"][1]), 1)),
      ("iwue maize irr", f(iw["maize"]["irrigated"][0], 1)), ("iwue maize rain", f(iw["maize"]["rainfed"][0], 1)), ("iwue soy d", f(abs(iw["soy"]["irr_minus_rain"][0]), 1)),
      ("iwue soy irr", f(iw["soy"]["irrigated"][0], 1)), ("iwue soy rain", f(iw["soy"]["rainfed"][0], 1)), ("iwue int", f(iw["interaction"][0], 1)), ("iwue int lo", f(iw["interaction"][1], 1)), ("iwue int hi", f(iw["interaction"][2], 1)),
      ("iwue dt m", f(S["gpp_per_gc"]["iwue_dt"]["maize"]["irr_minus_rain"][0], 1)), ("iwue dt s", f(S["gpp_per_gc"]["iwue_dt"]["soy"]["irr_minus_rain"][0], 1)),
      ("nee/g m", f(S["gpp_per_gc"]["nee_per_g"]["maize"]["irr_minus_rain"][0], 1)), ("nee/g s", f(S["gpp_per_gc"]["nee_per_g"]["soy"]["irr_minus_rain"][0], 1)),
      ("iwue cropdiff irr", f(iw["US-Ne2_maize_minus_soy"][0], 1)), ("iwue cropdiff rain", f(iw["US-Ne3_maize_minus_soy"][0], 1))]
for k in ("driest", "middle", "wettest"):
    C += [(f"iwue class {k}", f(W_[k]["iwue_nt|maize"]["irr_minus_rain"][0], 1))]
C += [("iwue wettest lo", f(W_["wettest"]["iwue_nt|maize"]["irr_minus_rain"][1], 1)), ("iwue wettest hi", f(W_["wettest"]["iwue_nt|maize"]["irr_minus_rain"][2], 1)),
      ("iwue soy driest", f(W_["driest"]["iwue_nt|soy"]["irr_minus_rain"][0], 1)), ("iwue soy wettest", f(W_["wettest"]["iwue_nt|soy"]["irr_minus_rain"][0], 1)),
      ("gs soy wettest", f(W_["wettest"]["gs|soy"]["irr_minus_rain"][0], 1)), ("gc ratio wettest", f"{W_['wettest']['gs|maize']['irrigated'][0]/W_['wettest']['gs|maize']['rainfed'][0]*100-100:.0f}"),
      ("gpp ratio wettest", f"{W_['wettest']['GPP_NT_VUT_REF|maize']['irrigated'][0]/W_['wettest']['GPP_NT_VUT_REF|maize']['rainfed'][0]*100-100:.0f}")]
ct2 = S["conditional_deseasonalised"]
for c in ("maize", "soy"):
    for k in ("driest", "middle", "wettest"): C += [(f"deseas {c} {k}", f(ct2[c][k]["dLE"][0], 1))]
    for m in ("6", "7", "8"): C += [(f"month {c} {m}", f(ct2[c]["by_month"][m][0], 1))]
C += [("deseas maize driest lo", f(ct2["maize"]["driest"]["dLE"][1], 1)), ("deseas maize wettest hi", f(ct2["maize"]["wettest"]["dLE"][2], 1)),
      ("deseas soy wettest lo", f(ct2["soy"]["wettest"]["dLE"][1], 1)), ("deseas soy wettest hi", f(ct2["soy"]["wettest"]["dLE"][2], 1, True))]
cp = S["compound"]["hot_top20pct_median_JA"]
for c in ("maize", "soy"):
    o = cp[c]["dle"]
    C += [(f"cmp {c} cw", f(o["cool_wet"][0], 1, True)), (f"cmp {c} cw lo", f(o["cool_wet"][1], 1)), (f"cmp {c} cw hi", f(o["cool_wet"][2], 1)),
          (f"cmp {c} hd", f(o["hot_dry"][0], 1, True)), (f"cmp {c} hd lo", f(o["hot_dry"][1], 1)), (f"cmp {c} hd hi", f(o["hot_dry"][2], 1)),
          (f"cmp {c} hot", f(o["reg"]["hot_effect"][0], 1, True)), (f"cmp {c} dry", f(o["reg"]["dry_effect"][0], 1, True)),
          (f"cmp {c} syn", f(o["reg"]["synergy"][0], 1, True)), (f"cmp {c} syn lo", f(o["reg"]["synergy"][1], 1)), (f"cmp {c} syn hi", f(o["reg"]["synergy"][2], 1)),
          (f"cmp {c} H syn", f(cp[c]["dh"]["reg"]["synergy"][0], 1)), (f"cmp {c} EF irr hd", f(cp[c]["ef2"]["hot_dry"][0], 2)), (f"cmp {c} H irr hd", f(abs(cp[c]["h2"]["hot_dry"][0]), 0)), (f"cmp {c} H rain hd", f(cp[c]["h3"]["hot_dry"][0], 0, True)),
          (f"cmp {c} dta hd", f(cp[c]["dta"]["hot_dry"][0], 2, True)), (f"cmp {c} dta cw", f(cp[c]["dta"]["cool_wet"][0], 2, True))]
C += [("cmp EF syn maize", f(cp["maize"]["def"]["reg"]["synergy"][0], 2, True)), ("cmp dta syn soy", f(cp["soy"]["dta"]["reg"]["synergy"][0], 2, True)),
      ("cmp cropdiff cw", f(cp["cropdiff_dle"]["cool_wet"][0], 1, True)), ("cmp cropdiff hd", f(cp["cropdiff_dle"]["hot_dry"][0], 1, True)),
      ("cmp n maize hd", str(cp["maize"]["n_days"]["hot_dry"])), ("cmp n soy hd", str(cp["soy"]["n_days"]["hot_dry"]))]
for key, lab in (("hot_top10pct_median_JA", "sens10"), ("hot_top20pct_tercile_JA", "senster"), ("hot_top20pct_median_JJA", "sensjja")):
    C += [(lab, f(S["compound"][key]["maize"]["dle"]["reg"]["synergy"][0], 1, True))]
cs = S["common_support"]; ce = S["compound_extra"]; sb = S["storage_by_class"]; cd = B["sensitivity_commondate"]
C += [("cs int", f(cs["interaction"][0], 1, True)), ("cs int lo", f(cs["interaction"][1], 1, True)), ("cs int hi", f(cs["interaction"][2], 1, True)),
      ("cs maize", f(cs["maize"]["standardised"][0], 1)), ("cs soy", f(cs["soy"]["standardised"][0], 1)), ("cs n", str(cs["n_strata"])),
      ("ante m", f(ce["maize"]["synergy_antecedent"][0], 1, True)), ("ante m lo", f(ce["maize"]["synergy_antecedent"][1], 1)), ("ante m hi", f(ce["maize"]["synergy_antecedent"][2], 1)),
      ("loyo m min", f(ce["maize"]["synergy_loyo_min"], 1, True)), ("loyo m max", f(ce["maize"]["synergy_loyo_max"], 1, True)), ("loyo s min", f(ce["soy"]["synergy_loyo_min"], 1)), ("loyo s max", f(ce["soy"]["synergy_loyo_max"], 1, True)),
      ("ep m", str(ce["maize"]["cells"]["hot_dry"]["n_episodes"])), ("ep s", str(ce["soy"]["cells"]["hot_dry"]["n_episodes"])),
      ("stor rain wet", f(sb["maize|wettest"]["rainfed_storage_mm"][1], 0)), ("stor irr wet", f(sb["maize|wettest"]["irrigated_storage_mm"][1], 0)),
      ("cd dh min", f(min(cd[k]["maize"]["h"][0] for k in cd if k != "excluded_by_config_and_crop"), 0)), ("cd dh max", f(max(cd[k]["maize"]["h"][0] for k in cd if k != "excluded_by_config_and_crop"), 0)),
      ("cd margin min", f(min(cd[k]["maize"]["margin"][0] for k in cd if k != "excluded_by_config_and_crop"), 0, True)), ("cd margin max", f(max(cd[k]["maize"]["margin"][0] for k in cd if k != "excluded_by_config_and_crop"), 0, True)),
      ("cd cropdiff min", f(min(cd[k]["crop_difference"]["h"][0] for k in cd if k != "excluded_by_config_and_crop"), 0)), ("cd cropdiff max", f(max(cd[k]["crop_difference"]["h"][0] for k in cd if k != "excluded_by_config_and_crop"), 0))]
DROP = {"cond m", "cond s", "bin ('maize', 0)", "bin ('maize', 1)", "bin ('maize', 2)", "dep ne3 10", "dTa m", "dTa int",
        "uns dh", "uns dq", "tc n", "iwue class driest", "iwue class middle", "iwue class wettest", "cmp maize dta hd", "sens10", "sensjja"}  # shortened draft: moved to supplement

# ---------------- final-version additions: leaf area and dryness gradient ----------------
LA = S["leaf_area"]; E_ = LA["extended"]; m_ = LA["measured_JA"]; G = S["compound_gradient"]
C += [("lai m irr", f(m_["maize"]["Ne2"], 2)), ("lai m rain", f(m_["maize"]["Ne3"], 2)), ("lai m d", f(m_["maize"]["d"], 2, True)),
      ("lai s irr", f(m_["soy"]["Ne2"], 2)), ("lai s rain", f(m_["soy"]["Ne3"], 2)), ("lai s d", f(m_["soy"]["d"], 2, True)),
      ("cal m rmse", f(LA["calibration"]["maize|lin"]["loyo_rmse"], 2)), ("cal m r2", f(LA["calibration"]["maize|lin"]["loyo_r2"], 2)),
      ("cal s rmse", f(LA["calibration"]["soy|lin"]["loyo_rmse"], 2)), ("cal s r2", f(LA["calibration"]["soy|lin"]["loyo_r2"], 2)), ("cal r", f(LA["modis_vs_measured_contrast_r"], 2)),
      ("dlai m", f(E_["dLAI maize"][0], 2, True)), ("dlai m lo", f(E_["dLAI maize"][1], 2, True)), ("dlai m hi", f(E_["dLAI maize"][2], 2, True)),
      ("dlai s", f(E_["dLAI soy"][0], 2, True)), ("dlai s lo", f(E_["dLAI soy"][1], 2, True)), ("dlai s hi", f(E_["dLAI soy"][2], 2, True)),
      ("dlai diff", f(E_["crop diff in dLAI"][0], 2, True)), ("dlai diff lo", f(E_["crop diff in dLAI"][1], 2, True)), ("dlai diff hi", f(E_["crop diff in dLAI"][2], 2, True)),
      ("adj before", f(E_["crop diff in dLE"][0], 1, True)), ("adj before lo", f(E_["crop diff in dLE"][1], 1, True)), ("adj before hi", f(E_["crop diff in dLE"][2], 1, True)),
      ("adj after", f(E_["crop diff in dLE | dLAI"][0], 1, True)), ("adj after lo", f(E_["crop diff in dLE | dLAI"][1], 1, True)), ("adj after hi", f(E_["crop diff in dLE | dLAI"][2], 1, True)),
      ("slope common", f(E_["dLE per unit dLAI (common)"][0], 1)), ("slope common lo", f(E_["dLE per unit dLAI (common)"][1], 1)), ("slope common hi", f(E_["dLE per unit dLAI (common)"][2], 1)),
      ("slope soy", f(E_["slope soy"][0], 0, True)), ("slope soy lo", f(E_["slope soy"][1], 0)), ("slope soy hi", f(E_["slope soy"][2], 0)), ("slope maize", f(E_["slope maize"][0], 0, True)),
      ("grad ter", f(G["tercile"]["maize"]["synergy"][0], 1, True)), ("grad ter lo", f(G["tercile"]["maize"]["synergy"][1], 1)), ("grad ter hi", f(G["tercile"]["maize"]["synergy"][2], 1)),
      ("grad qui", f(G["quintile"]["maize"]["synergy"][0], 1, True)), ("grad qui lo", f(G["quintile"]["maize"]["synergy"][1], 1)), ("grad qui hi", f(G["quintile"]["maize"]["synergy"][2], 1, True)),
      ("grad dec", f(G["decile"]["maize"]["synergy"][0], 1, True)), ("grad dec n", str(G["decile"]["maize"]["n_hotdry"])), ("grad dec yrs", str(G["decile"]["maize"]["n_years_hotdry"])),
      ("grad ter yrs", str(G["tercile"]["maize"]["n_years_hotdry"]))]
lai2004 = [r for r in LA["per_year_table"] if int(r["year"]) == 2004][0]; C += [("lai 2004", f(lai2004["d"], 2))]
pk = LA["measured_peak_range"]; C += [("peak rain m", f"{pk['US-Ne3|maize'][0]:.1f}--{pk['US-Ne3|maize'][1]:.1f}"), ("peak irr m", f"{pk['US-Ne2|maize'][0]:.1f}--{pk['US-Ne2|maize'][1]:.1f}")]
# numbers now in the supplement rather than the main text
DROP |= {"doc LE", "conf LE", "closure ratio", "VPD_ERA", "SW", "SWC10 rain", "Sroot rain", "P ratio", "ne1ne3 EF", "bi abs", "bi diff", "ratio", "ir21", "ir22",
         "gs closure", "gs rain", "gppnt ne3", "gppdt ne3", "ne2 spec range", "ne2 era5", "ne3 spec range", "dep ne2 25", "dep ne2 25 adj", "dep ne3 25", "daylight",
         "hot n m", "hot n s", "ef2", "ef3", "h2", "h3", "h2 hot", "h2 normal", "frac", "soy ef2", "soy ef3", "int le3", "int ef2", "int h2", "int h3", "s3 hot", "dTa s",
         "dq s", "dth s", "dh s", "ev th", "ev q", "ev h", "ev tw th", "ev tw q", "snd tw th", "snd tw q", "ev n", "cal tr", "cal ho", "cal b4 tr", "cal b4 ho",
         "slope diff", "pooled", "expl", "frac expl", "ho means", "ho dle crop", "mean dle m", "mean dle s", "uns dth", "uns net", "uns int dh", "uns int margin", "uns n",
         "sat irr m", "sat rain m", "sat irr s", "sat rain s", "tc b14 irr", "tc b14 rain", "netrad min", "hot june s", "hot june m", "ho dhle", "cropdiff H irr", "cropdiff H rain",
         "cropdiff EF irr", "cropdiff EF rain", "cropdiff Rn irr", "cropdiff Rn rain", "iwue maize irr", "iwue maize rain", "iwue soy irr", "iwue soy rain", "iwue dt m", "iwue dt s",
         "nee/g m", "nee/g s", "iwue cropdiff irr", "iwue cropdiff rain", "iwue wettest lo", "iwue wettest hi", "iwue soy driest", "iwue soy wettest", "gs soy wettest",
         "senster", "ante m lo", "ante m hi", "loyo s min", "loyo s max", "stor rain wet", "stor irr wet", "cd dh min", "cd dh max", "cd margin min", "cd margin max", "cd cropdiff min", "cd cropdiff max",
         "cmp maize H syn", "cmp soy H syn", "cmp soy EF irr hd", "cmp maize EF irr hd", "cmp maize dta cw", "cmp soy dta cw", "cmp soy dta hd", "cmp EF syn maize", "cmp dta syn soy", "cmp maize cw hi", "cmp soy hd lo", "cmp soy hd hi",
         "cmp maize hot", "net diff", "cs maize", "cs soy", "noncross", "noncross n", "doc bl", "cu int margin", "rp n", "r2 m", "r2 s", "dq m", "dth m", "int dq", "int dth", "abs shift min", "abs shift max", "dh shift min", "dh shift max", "sel m all", "sel m sim", "trend m", "trend s", "flow", "WUE maize", "SWC10 maize", "SWC10 soy", "SWC10 int", "Sroot maize", "Sroot soy", "Sroot int", "GPPDT int", "H int", "Rn maize", "Rn soy", "VPD maize", "VPD soy", "Ta maize", "Ta soy", "GPP maize", "NEE int", "EF soy", "EF int", "EF maize", "H maize", "H soy", "LE soy lo", "LE soy hi"}
C = [(k, v) for k, v in C if k not in DROP]

miss = [(k, v) for k, v in C if v not in TEX]
print(f"{len(C) - len(miss)}/{len(C)} values found")
for k, v in miss: print("MISSING", k, v)
sys.exit(1 if miss else 0)
