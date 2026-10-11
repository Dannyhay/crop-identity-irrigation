"""Final-version figures. Every plotted number is read from results/surface.json, results/bl.json or the saved CSVs;
nothing is recomputed here except the held-out predictions in Fig. 5f. Main: Fig1 design+surface, Fig2 diagnostics,
Fig3 leaf area, Fig4 compound + dryness gradient, Fig5 boundary layer. Supplement: S1 PCMCI (copied), S2 dryness,
S3 hot-day composite, S4 EF cells, S5 depletion, S6 LAI calibration, S7 boundary-layer evaluation."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, os, shutil, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
R = RESULTS + ""; W = WORK + ""; FIG = FIGURES + ""; L = RES_LAI + ""
os.makedirs(FIG, exist_ok=True)
S = json.load(open(f"{R}/surface.json")); B = json.load(open(f"{R}/bl.json"))
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "savefig.dpi": 300})
MZ, SY, GY, DK = "#1b6ca8", "#c2701c", "#767676", "#2f6b4f"; COL = {"maize": MZ, "soy": SY}; LAB = {"maize": "maize", "soy": "soybean"}
def save(f, name):
    f.savefig(f"{FIG}/{name}.pdf", bbox_inches="tight"); f.savefig(f"{FIG}/{name}.png", bbox_inches="tight", dpi=300); plt.close(f)
def panel(ax, letter, x=-0.17, y=1.04):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom", ha="left")
def ebar(ax, x, m, lo, hi, col, horizontal=False, **kw):
    if horizontal: ax.errorbar(m, x, xerr=[[m - lo], [hi - m]], fmt=kw.pop("fmt", "o"), color=col, capsize=2.5, lw=1.2, **kw)
    else: ax.errorbar(x, m, yerr=[[m - lo], [hi - m]], fmt=kw.pop("fmt", "o"), color=col, capsize=2.5, lw=1.2, **kw)

# ======================= FIG 1: design and surface contrast =======================
T = pd.read_csv(f"{W}/crop_manifest.csv"); CK = pd.read_csv(f"{W}/crop_check.csv").set_index(["site", "year"])
AN = pd.read_csv(f"{R}/annual_Ne2_Ne3.csv"); AN = AN[AN.n_hours >= 100]; t1 = S["table1"]; bi = S["between_irrigated"]
f = plt.figure(figsize=(7.2, 6.6)); gs = f.add_gridspec(3, 1, height_ratios=[0.75, 1.55, 0.95], hspace=.55)
a1 = f.add_subplot(gs[0])
for i, s in enumerate(["US-Ne1", "US-Ne2", "US-Ne3"]):
    for _, r in T[T.site == s].iterrows():
        col = COL[r.crop]; doc = r.source == "documented"
        a1.add_patch(Rectangle((r.year - .42, 2 - i - .36), .84, .72, facecolor=col, alpha=1 if doc else .45, edgecolor="k" if not doc else "none", lw=.5, ls="--"))
        if (s, r.year) in CK.index and CK.loc[(s, r.year), "classifier"] != r.crop: a1.plot(r.year, 2 - i, marker="x", color="k", ms=5, mew=1.1)
a1.set_xlim(2000.3, 2024.7); a1.set_ylim(-.6, 2.6); a1.set_yticks([2, 1, 0]); a1.set_yticklabels(["US-Ne1\n(irrigated)", "US-Ne2\n(irrigated)", "US-Ne3\n(rainfed)"], fontsize=7)
a1.spines["left"].set_visible(False); a1.tick_params(left=False, labelsize=7); a1.set_xticks(range(2002, 2025, 2))
h = [Rectangle((0, 0), 1, 1, fc=MZ), Rectangle((0, 0), 1, 1, fc=SY), Rectangle((0, 0), 1, 1, fc="w", ec="k", lw=.5, ls="--"), plt.Line2D([], [], marker="x", color="k", ls="none", ms=5)]
a1.legend(h, ["maize", "soybean", "rotation rule (no record)", "flux classifier disagrees"], frameon=False, fontsize=6.3, ncol=4, loc="lower center", bbox_to_anchor=(.5, .98))
panel(a1, "a", x=-0.115, y=1.0)
g0 = gs[1].subgridspec(1, 2, width_ratios=[2.6, 1.2], wspace=.32); ax = f.add_subplot(g0[0]); ax2 = f.add_subplot(g0[1])
for _, r in AN.iterrows():
    col = COL.get(r.crop_Ne2, GY) if r.matched else GY
    ax.bar(r.year, r.dLE, color=col, alpha=1 if (r.matched and r.tier == "documented") else (.45 if r.matched else .3), width=.76, edgecolor="k" if (not r.matched or r.tier != "documented") else "none", lw=.6, hatch="///" if not r.matched else "")
ax.axhline(0, color="k", lw=.7); ax.set_ylabel("$\\Delta$LE, US-Ne2 $-$ US-Ne3 (W m$^{-2}$)"); ax.set_xlabel("year"); ax.set_xticks(range(2002, 2025, 3)); ax.tick_params(labelsize=7)
hh = [Rectangle((0, 0), 1, 1, fc=MZ), Rectangle((0, 0), 1, 1, fc=SY), Rectangle((0, 0), 1, 1, fc="w", ec="k", lw=.6), Rectangle((0, 0), 1, 1, fc="w", ec="k", hatch="///")]
ax.legend(hh, ["maize", "soybean", "rotation rule", "crop mismatched"], frameon=False, fontsize=6.2, ncol=4, loc="lower center", bbox_to_anchor=(.5, 1.005), handlelength=1.3, columnspacing=1.1, handletextpad=.4)
for i, c in enumerate(("maize", "soy")):
    m, lo, hi = t1["LE"][c]; ebar(ax2, i, m, lo, hi, COL[c], ms=6); ax2.text(i, hi + 2.5, f"n={S['sample']['n_' + c]}", ha="center", fontsize=6.5, color=COL[c])
v = np.array(bi["dLE_values"]); ax2.scatter(np.full(len(v), 2) + np.random.default_rng(1).uniform(-.12, .12, len(v)), v, s=8, color=GY, alpha=.8)
m, lo, hi = bi["dLE"]; ebar(ax2, 2, m, lo, hi, "k", ms=5)
ax2.axhline(0, color="k", lw=.7); ax2.set_xlim(-.6, 2.6); ax2.set_xticks([0, 1, 2]); ax2.set_xticklabels(["maize\nirr$-$rain", "soybean\nirr$-$rain", "maize\nirr$-$irr"], fontsize=6.5)
ax2.set_ylabel("mean $\\Delta$LE (W m$^{-2}$)"); ax2.tick_params(labelsize=7)
VARS = [("LE", "$\\Delta$LE\n(W m$^{-2}$)", 1), ("H", "$\\Delta$H\n(W m$^{-2}$)", 1), ("EF", "$\\Delta$EF\n($\\times$100)", 100), ("GPP_NT", "$\\Delta$GPP\n($\\mu$mol m$^{-2}$s$^{-1}$)", 1),
        ("gs", "$\\Delta g_s$ (median)\n(mm s$^{-1}$)", 1), ("SWC10", "$\\Delta$SWC 10 cm\n(pp)", 1), ("Ta", "$\\Delta T_a$\n(K)", 1)]
g1 = gs[2].subgridspec(1, len(VARS), wspace=.42); axs = [f.add_subplot(g1[k]) for k in range(len(VARS))]
for k, (vn, lab, sc) in enumerate(VARS):
    a = axs[k]
    for i, c in enumerate(("maize", "soy")):
        m, lo, hi = [sc * z for z in t1[vn][c]]; ebar(a, i, m, lo, hi, COL[c], horizontal=True, ms=4.5)
    a.axvline(0, color="k", lw=.6, ls=":"); a.set_ylim(-.55, 1.55); a.set_yticks([0, 1]); a.set_yticklabels(["maize", "soy"] if k == 0 else []); a.set_title(lab, fontsize=6.3, pad=5); a.tick_params(labelsize=6)
panel(ax, "b", x=-0.085, y=1.13); panel(ax2, "c", x=-0.30, y=1.13); panel(axs[0], "d", x=-0.62, y=1.32)
save(f, "Fig1_design_surface")

# ======================= FIG 2: diagnostics =======================
CV = pd.read_csv(f"{R}/vpd_curves.csv"); CT2 = S["conditional_deseasonalised"]; WC = S["gpp_per_gc"]["by_wetness_class"]
f = plt.figure(figsize=(7.2, 5.4)); gs = f.add_gridspec(2, 2, hspace=.62, wspace=.38)
for j, (s, t) in enumerate((("US-Ne3", "rainfed field (US-Ne3)"), ("US-Ne2", "irrigated field (US-Ne2)"))):
    a = f.add_subplot(gs[0, j])
    for c in ("maize", "soy"):
        g = CV[(CV.site == s) & (CV.crop == c)]
        a.plot(g.vpd, g.LE, "-o", color=COL[c], ms=3.5, lw=1.2, label=LAB[c]); a.fill_between(g.vpd, g.lo, g.hi, color=COL[c], alpha=.18, lw=0)
    vr = S["vpd_response"][f"{s}|LE"]
    a.text(.5, -.30, "soybean $-$ maize slope: %+.1f [%+.1f, %+.1f] W m$^{-2}$ hPa$^{-1}$" % tuple(vr["soy_minus_maize"][:3]), transform=a.transAxes, fontsize=6, ha="center", va="top")
    a.set_title(t, fontsize=7.5); a.set_xlabel("VPD (hPa)"); a.set_ylabel("midday LE (W m$^{-2}$)" if j == 0 else ""); a.tick_params(labelsize=7)
    if j == 0: a.legend(frameon=False, fontsize=6.5, loc="upper left")
    panel(a, "ab"[j], x=-.22 if j == 0 else -.14, y=1.06)
a = f.add_subplot(gs[1, 0])
for c, off in (("maize", -.12), ("soy", .12)):
    for t, k in enumerate(("driest", "middle", "wettest")):
        o = CT2[c][k]["dLE"]; ebar(a, t + off, *o, COL[c], ms=4.5); a.text(t + off, o[2] + 2.5, str(CT2[c][k]["n_days"]), ha="center", fontsize=5.5, color=COL[c])
a.axhline(0, color="k", lw=.6, ls=":"); a.set_xticks([0, 1, 2]); a.set_xticklabels(["driest", "middle", "wettest"], fontsize=6.5)
a.set_xlabel("rainfed root-zone storage, July$-$August\n(anomaly from day-of-year climatology, pooled terciles)", fontsize=6.8); a.set_ylabel("daily midday $\\Delta$LE (W m$^{-2}$)", fontsize=7); a.tick_params(labelsize=7); panel(a, "c", x=-.22, y=1.06)
a = f.add_subplot(gs[1, 1])
for c, off in (("maize", -.12), ("soy", .12)):
    for t, k in enumerate(("driest", "middle", "wettest")):
        o = WC[k][f"iwue_nt|{c}"]["irr_minus_rain"]; ebar(a, t + off, *o, COL[c], ms=4.5); g = WC[k][f"gs|{c}"]["irr_minus_rain"][0]
        a.text(t + off, o[1] - 3.5, "$\\Delta g_s$\n%+.1f" % g, ha="center", va="top", fontsize=5.5, color=COL[c])
a.axhline(0, color="k", lw=.6, ls=":"); a.set_xticks([0, 1, 2]); a.set_xticklabels(["driest", "middle", "wettest"], fontsize=6.5)
a.set_xlabel("rainfed root-zone storage, July$-$August", fontsize=6.8); a.set_ylabel("$\\Delta$(GPP / $g_s$) ($\\mu$mol mol$^{-1}$)", fontsize=7); a.set_ylim(-68, 12); a.tick_params(labelsize=7); panel(a, "d", x=-.22, y=1.06)
save(f, "Fig2_diagnostics")

# ======================= FIG 3: leaf area =======================
LA = S["leaf_area"]; d = pd.read_csv(f"{L}/nacp_mci_clean.csv").dropna(subset=["LAIgreen"]); d["crop"] = d.Crop.map({"Corn": "maize", "Bt Corn": "maize", "Soybean": "soy"})
EX = pd.DataFrame(LA["per_year_extended"]).dropna(subset=["dle"]); ST = LA["extended"]
f = plt.figure(figsize=(7.2, 3.1)); gs = f.add_gridspec(1, 2, wspace=.38, width_ratios=[1, 1.15])
a = f.add_subplot(gs[0])
for (fld, c), g in d[d.Field.isin([2, 3])].groupby(["Field", "crop"]):
    for y, gy in g.groupby("Year"): a.plot(gy.DOY, gy.LAIgreen, "-" if fld == 2 else "--", color=COL[c], lw=1, alpha=.85)
for c in ("maize", "soy"):
    for fld, ls in ((2, "-"), (3, "--")): a.plot([], [], ls, color=COL[c], label=f"{LAB[c]}, {'irrigated' if fld == 2 else 'rainfed'}")
a.axvspan(182, 243, color=".92", zorder=0); a.legend(frameon=False, fontsize=6, loc="upper left"); a.set_xlabel("day of year"); a.set_ylabel("measured green LAI (m$^2$ m$^{-2}$)"); a.tick_params(labelsize=7)
a.text(212, 0.25, "July$-$August", ha="center", fontsize=6, color=".35"); panel(a, "a", x=-.20, y=1.04)
a = f.add_subplot(gs[1])
for c in ("maize", "soy"):
    x = EX[EX.crop == c]; meas = x.dlai_meas.notna()
    a.scatter(x.dlai[~meas], x.dle[~meas], color=COL[c], s=22, label=LAB[c] if c == "maize" else LAB[c]); a.scatter(x.dlai[meas], x.dle[meas], facecolor="w", edgecolor=COL[c], s=30, lw=1.3)
    for _, r in x.iterrows(): a.annotate(str(int(r.year))[2:], (r.dlai, r.dle), fontsize=5.3, xytext=(2.5, 1.5), textcoords="offset points", color=COL[c])
    b = np.polyfit(x.dlai, x.dle, 1); xx = np.linspace(x.dlai.min(), x.dlai.max(), 10); a.plot(xx, np.polyval(b, xx), color=COL[c], lw=1)
a.scatter([], [], facecolor="w", edgecolor="k", s=30, lw=1.3, label="measured-LAI year")
a.axhline(0, color="k", lw=.6, ls=":"); a.axvline(0, color="k", lw=.6, ls=":"); a.set_xlabel("$\\Delta$LAI, irrigated $-$ rainfed, July$-$August (m$^2$ m$^{-2}$)"); a.set_ylabel("annual midday $\\Delta$LE, July$-$August (W m$^{-2}$)")
a.legend(frameon=False, fontsize=6, loc="lower right"); a.tick_params(labelsize=7)
a.text(.02, .97, "crop difference in $\\Delta$LE\n%+.0f [%+.0f, %+.0f] W m$^{-2}$ unadjusted\n%+.0f [%+.0f, %+.0f] given $\\Delta$LAI" % (*ST["crop diff in dLE"], *ST["crop diff in dLE | dLAI"]), transform=a.transAxes, fontsize=5.8, va="top")
panel(a, "b", x=-.20, y=1.04)
save(f, "Fig3_leafarea")

# ======================= FIG 4: diurnal, compound hot x dry, dryness gradient =======================
DI = pd.read_csv(f"{R}/diurnal.csv"); CP = S["compound"]["hot_top20pct_median_JA"]; GR = S["compound_gradient"]
CELLS = ("cool_wet", "cool_dry", "hot_wet", "hot_dry"); CL = ["cool\nwet", "cool\ndry", "hot\nwet", "hot\ndry"]
f = plt.figure(figsize=(7.2, 5.0)); gs = f.add_gridspec(2, 3, hspace=.62, wspace=.5, height_ratios=[1.0, 1.05])
a = f.add_subplot(gs[0, :])
for c, ls in (("maize", "-"), ("soy", "--")):
    g = DI[DI.crop == c]
    a.plot(g.hour + .5, g.dLE, ls, color=COL[c], marker="o", ms=3, lw=1.2, label=f"$\\Delta$LE {LAB[c]}"); a.fill_between(g.hour + .5, g.dLE_lo, g.dLE_hi, color=COL[c], alpha=.15, lw=0)
    a.plot(g.hour + .5, g.dH, ls, color="#8c3b3b" if c == "maize" else "#d9a3a3", marker="s", ms=2.5, lw=1, label=f"$\\Delta$H {LAB[c]}")
a.axvspan(11, 16, color=".92", zorder=0); a.axhline(0, color="k", lw=.7); a.set_xlabel("hour (local standard time, interval midpoint)"); a.set_ylabel("irrigated $-$ rainfed (W m$^{-2}$)")
a.set_xticks(range(6, 20, 2)); a.legend(frameon=False, fontsize=6.2, ncol=4, loc="lower center", bbox_to_anchor=(.5, 1.0)); a.tick_params(labelsize=7); panel(a, "a", x=-.075, y=1.04)
a.text(13.5, -22, "11$-$16 LST\nanalysis window", ha="center", va="center", fontsize=6, color=".35")
for j, (v, lab) in enumerate((("dle", "$\\Delta$LE, irrigated $-$ rainfed (W m$^{-2}$)"), ("dh", "$\\Delta$H, irrigated $-$ rainfed (W m$^{-2}$)"))):
    a = f.add_subplot(gs[1, j]); x = np.arange(4)
    for i, c in enumerate(("maize", "soy")):
        vv = np.array([CP[c][v][k] for k in CELLS]); a.bar(x + (i - .5) * .36, vv[:, 0], width=.34, color=COL[c], alpha=.9)
        a.errorbar(x + (i - .5) * .36, vv[:, 0], yerr=[vv[:, 0] - vv[:, 1], vv[:, 2] - vv[:, 0]], fmt="none", ecolor="k", capsize=2, lw=.8)
    a.axhline(0, color="k", lw=.6); a.set_xticks(x); a.set_xticklabels(CL, fontsize=6.3); a.set_ylabel(lab, fontsize=6.8); a.tick_params(labelsize=7)
    sm, ss = CP["maize"][v]["reg"]["synergy"], CP["soy"][v]["reg"]["synergy"]
    a.text(.02, .97 if v == "dle" else .03, "synergy\nmaize %+.0f [%+.0f, %+.0f]\nsoybean %+.0f [%+.0f, %+.0f]" % (*sm, *ss), transform=a.transAxes, fontsize=5.6, va="top" if v == "dle" else "bottom")
    panel(a, "bc"[j], x=-.36, y=1.04)
    if j == 0:
        n = CP["maize"]["n_days"]; ns = CP["soy"]["n_days"]
        for k_, k in enumerate(CELLS): a.text(x[k_], -0.31, "%d / %d" % (n[k], ns[k]), transform=a.get_xaxis_transform(), ha="center", fontsize=4.8, color=".3")
        a.set_ylim(-20, 112)
a = f.add_subplot(gs[1, 2]); cuts = ["median", "tercile", "quintile", "decile"]; x = np.arange(4)
for i, c in enumerate(("maize", "soy")):
    vv = np.array([GR[k][c]["synergy"] for k in cuts]); a.errorbar(x + (i - .5) * .22, vv[:, 0], yerr=[vv[:, 0] - vv[:, 1], vv[:, 2] - vv[:, 0]], fmt="o", color=COL[c], ms=4.5, capsize=2.5, lw=1.2)
    for k_, k in enumerate(cuts): a.text(x[k_] + (i - .5) * .22, .96, "%d" % GR[k][c]["n_years_hotdry"], transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=5, color=COL[c])
a.text(.02, .985, "summers:", transform=a.transAxes, ha="left", va="top", fontsize=4.8, color=".3")
a.axhline(0, color="k", lw=.6, ls=":"); a.set_xticks(x); a.set_xticklabels(["median", "tercile", "quintile", "decile"], fontsize=6.3); a.set_xlabel("dryness cut (rainfed storage anomaly\nbelow pooled quantile)", fontsize=6.3); a.set_ylim(-45, 100)
a.set_ylabel("synergy in $\\Delta$LE (W m$^{-2}$)", fontsize=6.8); a.tick_params(labelsize=7); panel(a, "d", x=-.36, y=1.04)
save(f, "Fig4_compound")

# ======================= FIG 5: boundary layer =======================
D = pd.read_csv(f"{W}/r1_campaign.csv"); D = D[D.config == "ri031"].copy(); ok = np.ones(len(D), bool)
for s_ in ("Ne2", "Ne3"):
    for t_ in ("", "14"): ok &= D[f"theta{t_}_{s_}"].between(280, 330) & D[f"h{t_}_{s_}"].between(50, 5000) & D[f"q{t_}_{s_}"].between(0.5, 40)
D = D[ok]
for v in ("h", "LE_mid", "wth_int", "wq_int"): D[f"d{v}"] = D[f"{v}_Ne2"] - D[f"{v}_Ne3"]
TR = B["transfer"]
f = plt.figure(figsize=(7.4, 5.3)); gs = f.add_gridspec(2, 6, hspace=.65, wspace=1.6)
CFGS = [("ri024", "^", "Ri 0.24"), ("ri031", "o", "Ri 0.31"), ("ri039", "v", "Ri 0.39"), ("cu", "*", "cumulus on"), ("closure", "P", "closure-scaled"), ("ri031_unsaturated", "h", "unsaturated base")]
for k, (v, lab) in enumerate((("dh", "$\\Delta h$ (m)"), ("dq", "$\\Delta q$ (g kg$^{-1}$)"), ("dtheta", "$\\Delta\\theta$ (K)"))):
    a = f.add_subplot(gs[0, 2 * k:2 * k + 2])
    for i, c in enumerate(("maize", "soy")):
        for j, (cv, mk, _) in enumerate(CFGS):
            o = B[f"contrasts_{cv}"][c][v]
            a.errorbar(o[0], i + (j - 2.5) * .11, xerr=[[o[0] - o[1]], [o[2] - o[0]]], fmt=mk, color=COL[c], ms=4 if mk != "*" else 6, mfc=COL[c] if cv == "ri031" else "w", capsize=1.5, lw=.9)
    a.axvline(0, color="k", lw=.6, ls=":"); a.set_yticks([0, 1]); a.set_yticklabels(["maize", "soybean"] if k == 0 else []); a.set_xlabel(lab); a.tick_params(labelsize=7); panel(a, "abc"[k], x=-.12 if k else -.40, y=1.04)
    if k == 1: a.legend([plt.Line2D([], [], marker=m, color="k", ls="none", mfc="w" if cv != "ri031" else "k") for cv, m, _ in CFGS], [l for _, _, l in CFGS], frameon=False, fontsize=6, ncol=6, loc="lower center", bbox_to_anchor=(.5, 1.13), handletextpad=.2, columnspacing=0.9)
a = f.add_subplot(gs[1, :2]); c0 = B["contrasts_ri031"]; ccu = B["contrasts_cu"]
for i, c in enumerate(("maize", "soy")):
    for j, (v, col, lab) in enumerate((("dh", "#4a7fb5", "$\\Delta h$ (mixed-layer top)"), ("dlcl", "#b56a4a", "$\\Delta$LCL"), ("dmargin", DK, "$\\Delta(h-$LCL$)$"))):
        o = c0[c][v]; x = i + (j - 1) * .26; a.bar(x, o[0], width=.24, color=col, label=lab if i == 0 else None); a.errorbar(x, o[0], yerr=[[o[0] - o[1]], [o[2] - o[0]]], color="k", capsize=2, lw=.8)
    o = ccu[c]["dmargin"]; a.plot(i + .26, o[0], marker="*", color="k", ms=7, ls="none", label="cumulus on" if i == 0 else None)
a.axhline(0, color="k", lw=.7); a.set_xticks([0, 1]); a.set_xticklabels(["maize", "soybean"]); a.set_ylabel("irrigated $-$ rainfed (m)"); a.legend(frameon=False, fontsize=5.3, loc="lower right"); a.tick_params(labelsize=7); panel(a, "d", x=-.42, y=1.04)
a = f.add_subplot(gs[1, 2:4])
ALLC = [("ri031", "o"), ("ri024", "^"), ("ri039", "v"), ("cu", "*"), ("closure", "P"), ("beta01", "<"), ("beta03", ">"), ("divU5", "d"), ("noise1", "x"), ("noise2", "x"), ("noise3", "x"), ("ri031_unsaturated", "h")]
for i, c in enumerate(("maize", "soy")):
    o = B["crossing_ri031"][c]["net_pp"]; a.bar(i, o[0], width=.45, color=COL[c], alpha=.85); a.errorbar(i, o[0], yerr=[[o[0] - o[1]], [o[2] - o[0]]], color="k", capsize=2.5, lw=.9)
    for j, (cv, mk) in enumerate(ALLC[1:]): a.plot(i + .30 + (j % 6) * .04, B[f"crossing_{cv}"][c]["net_pp"][0], marker=mk, color="k", ms=3.2, ls="none", mfc="w")
a.axhline(0, color="k", lw=.7); a.set_xticks([0, 1]); a.set_xticklabels(["maize", "soybean"]); a.set_ylabel("net change in LCL-crossing days (pp)", fontsize=7); a.tick_params(labelsize=7)
a.text(.98, .97, "bars: Ri 0.31\nmarkers: other\nconfigurations", transform=a.transAxes, ha="right", va="top", fontsize=5.5); panel(a, "e", x=-.42, y=1.04)
a = f.add_subplot(gs[1, 4:])
for c in ("maize", "soy"):
    g = D[D.crop == c]; a.scatter(g.dLE_mid, g.dh, s=4, color=COL[c], alpha=.35, lw=0)
    xx = np.linspace(g.dLE_mid.quantile(.02), g.dLE_mid.quantile(.98), 10); a.plot(xx, TR[c]["intercept"] + TR[c]["slope"] * xx, color=COL[c], lw=1.6); a.plot(TR[c]["mean_dLE"], TR[c]["mean_dh"], "D", color=COL[c], mec="k", ms=6)
a.axhline(0, color="k", lw=.5, ls=":"); a.axvline(0, color="k", lw=.5, ls=":"); a.set_ylim(-1200, 600); a.set_xlabel("midday $\\Delta$LE (W m$^{-2}$)"); a.set_ylabel("$\\Delta h$, 18 LST (m)"); a.tick_params(labelsize=7)
hp = TR["heldout_year_prediction"]
a.text(.03, .04, "intercept difference %+.0f m [%+.0f, %+.0f]\nheld-out $R^2$: %.2f (midday $\\Delta$LE),\n%.2f (daily $\\Delta\\overline{w'\\theta'}$, $\\Delta\\overline{w'q'}$)" % (*TR["intercept_difference"], hp["midday_dLE_common_line"]["r2"], hp["daily_kinematic_fluxes_common"]["r2"]), transform=a.transAxes, fontsize=5.4)
panel(a, "f", x=-.42, y=1.04)
save(f, "Fig5_boundarylayer")

# ======================= SUPPLEMENT =======================
for ext in ("pdf", "png"): shutil.copy(FIG_AUX + f"/FigD_pcmci.{ext}", f"{FIG}/FigS1_pcmci.{ext}")
# S2 dryness of summers
DRY = pd.read_csv(f"{R}/dryness.csv", index_col=0); f, a2 = plt.subplots(figsize=(7.0, 1.9)); x = DRY.index.values
a2.bar(x - .2, DRY.z10, width=.38, color=[("#8c3b3b" if v < -1 else GY) for v in DRY.z10], label="10 cm")
a2.bar(x + .2, DRY.zroot, width=.38, color=[("#8c3b3b" if v < -1 else "#b9b9b9") for v in DRY.zroot], hatch="////", ec="w", lw=0, label="0-125 cm storage")
a2.axhline(0, color="k", lw=.7); a2.axhline(-1, color="#8c3b3b", lw=.6, ls=":"); a2.set_ylabel("rainfed-field\nsoil-water anomaly ($\\sigma$)", fontsize=7); a2.set_xlabel("year")
a2.set_xticks(range(2002, 2025, 2)); a2.tick_params(labelsize=7); a2.legend(frameon=False, fontsize=6.3, ncol=2, loc="lower right"); save(f, "FigS2_dryness")
# S3 hot-day composite + within-summer tercile
H = S["hotdays"]["era5"]; CT = S["conditional"]
f = plt.figure(figsize=(7.2, 2.6)); gs = f.add_gridspec(1, 4, wspace=.6)
for j, (v, lab) in enumerate((("ef", "hot $-$ other days, EF"), ("h", "hot $-$ other days, H (W m$^{-2}$)"))):
    a = f.add_subplot(gs[0, j])
    for i, c in enumerate(("maize", "soy")):
        for k, fld in enumerate(("2", "3")):
            o = H[c][f"{v}{fld}_change"]; ebar(a, i + (k - .5) * .25, *o, COL[c], fmt="o" if fld == "2" else "s", mfc=COL[c] if fld == "2" else "w", ms=4.5)
    a.axhline(0, color="k", lw=.6, ls=":"); a.set_xticks([0, 1]); a.set_xticklabels(["maize", "soybean"]); a.set_ylabel(lab, fontsize=7); a.set_xlim(-.5, 1.5); a.tick_params(labelsize=7); panel(a, "ab"[j], x=-.36, y=1.04)
    if j == 0: a.legend([plt.Line2D([], [], marker="o", color="k", ls="none"), plt.Line2D([], [], marker="s", mfc="w", color="k", ls="none")], ["irrigated field", "rainfed field"], frameon=False, fontsize=6, loc="upper center")
a = f.add_subplot(gs[0, 2])
for i, c in enumerate(("maize", "soy")):
    ebar(a, i - .12, *H[c]["dTa_rain_minus_irr_normal"], COL[c], fmt="o", mfc="w", ms=4.5); ebar(a, i + .12, *H[c]["dTa_rain_minus_irr_hot"], COL[c], fmt="D", ms=4.5)
a.axhline(0, color="k", lw=.6, ls=":"); a.set_xticks([0, 1]); a.set_xticklabels(["maize", "soybean"]); a.set_xlim(-.5, 1.5); a.set_ylabel("$T_a$, rainfed $-$ irrigated (K)", fontsize=7); a.tick_params(labelsize=7); panel(a, "c", x=-.36, y=1.04)
a.legend([plt.Line2D([], [], marker="o", mfc="w", color="k", ls="none"), plt.Line2D([], [], marker="D", color="k", ls="none")], ["other days", "hot days"], frameon=False, fontsize=6, loc="upper right")
a = f.add_subplot(gs[0, 3])
for c, off in (("maize", -.12), ("soy", .12)):
    for b in [b for b in CT["bins"] if b["crop"] == c]: ebar(a, b["tercile"] + off, *b["dLE"], COL[c], ms=4.5)
a.axhline(0, color="k", lw=.6, ls=":"); a.set_xticks([0, 1, 2]); a.set_xticklabels(["driest", "middle", "wettest"], fontsize=6.5); a.set_xlabel("within-summer storage tercile\n(June$-$August)", fontsize=6.5); a.set_ylabel("daily midday $\\Delta$LE (W m$^{-2}$)", fontsize=7); a.tick_params(labelsize=7); panel(a, "d", x=-.36, y=1.04)
save(f, "FigS3_hotdays")
# S4 EF in the cells
f, a = plt.subplots(figsize=(3.4, 2.6)); x = np.arange(4)
for i, c in enumerate(("maize", "soy")):
    for fld, mk, mfc in (("ef2", "o", COL[c]), ("ef3", "s", "w")):
        vv = np.array([CP[c][fld][k] for k in CELLS]); a.errorbar(x + (i - .5) * .22, vv[:, 0], yerr=[vv[:, 0] - vv[:, 1], vv[:, 2] - vv[:, 0]], fmt=mk, color=COL[c], mfc=mfc, ms=4, capsize=2, lw=.9)
a.axhline(1, color="k", lw=.6, ls=":"); a.set_xticks(x); a.set_xticklabels(CL, fontsize=6.3); a.set_ylabel("evaporative fraction, $LE/(LE+H)$", fontsize=6.8); a.tick_params(labelsize=7)
a.legend([plt.Line2D([], [], marker="o", color="k", ls="none"), plt.Line2D([], [], marker="s", mfc="w", color="k", ls="none"), plt.Line2D([], [], color=MZ, lw=3), plt.Line2D([], [], color=SY, lw=3)], ["irrigated field", "rainfed field", "maize", "soybean"], frameon=False, fontsize=5.5, loc="upper left", ncol=2)
save(f, "FigS4_ef_cells")
# S5 depletion
DP = S["depletion"]; f = plt.figure(figsize=(7.2, 2.4)); gs = f.add_gridspec(1, 3, wspace=.45)
for j, s in enumerate(("US-Ne2", "US-Ne3")):
    a = f.add_subplot(gs[0, j])
    for k, lay in enumerate(("10cm", "25cm")):
        for c, off in (("maize", -.13), ("soy", .13)):
            o = DP[f"{s}|{lay}"][c]["rate"]; a.bar(k + off, o[0], width=.24, color=COL[c], alpha=1 if s == "US-Ne2" else .55); a.errorbar(k + off, o[0], yerr=[[o[0] - o[1]], [o[2] - o[0]]], color="k", capsize=2, lw=.8)
    a.set_xticks([0, 1]); a.set_xticklabels(["10 cm", "25 cm"]); a.set_ylabel("depletion rate (pp d$^{-1}$)" if j == 0 else ""); a.set_title("irrigated (US-Ne2)" if s == "US-Ne2" else "rainfed (US-Ne3)", fontsize=7); a.tick_params(labelsize=7); panel(a, "ab"[j], x=-.30, y=1.06)
a = f.add_subplot(gs[0, 2])
for k, s in enumerate(("US-Ne2", "US-Ne3")):
    for c, off in (("maize", -.13), ("soy", .13)):
        o = DP[f"{s}|root"][c]["rate"]; a.bar(k + off, o[0], width=.24, color=COL[c], alpha=1 if s == "US-Ne2" else .55); a.errorbar(k + off, o[0], yerr=[[o[0] - o[1]], [o[2] - o[0]]], color="k", capsize=2, lw=.8)
a.set_xticks([0, 1]); a.set_xticklabels(["irrigated", "rainfed"]); a.set_ylabel("storage loss, 0$-$125 cm (mm d$^{-1}$)", fontsize=7); a.tick_params(labelsize=7); a.set_title("root-zone storage", fontsize=7); panel(a, "c", x=-.42, y=1.06)
save(f, "FigS5_depletion")
# S6 LAI calibration and pixel purity
C = pd.read_csv(f"{L}/lai_calibration_pairs.csv"); rot2 = np.load(f"{L}/rot_US-Ne2.npy"); rot3 = np.load(f"{L}/rot_US-Ne3.npy")
f = plt.figure(figsize=(7.2, 2.6)); gs = f.add_gridspec(1, 3, wspace=.45, width_ratios=[1.3, 1, 1])
a = f.add_subplot(gs[0])
for c in ("maize", "soy"):
    x = C[C.crop == c]; a.scatter(x.wdrvi, x.lai, s=7, color=COL[c], alpha=.5); b = LA["calibration"][f"{c}|lin"]; xx = np.linspace(x.wdrvi.min(), x.wdrvi.max(), 20)
    a.plot(xx, np.polyval(b["coef_all"], xx), color=COL[c], label="%s: RMSE %.2f, $R^2$ %.2f" % (LAB[c], b["loyo_rmse"], b["loyo_r2"]))
a.legend(frameon=False, fontsize=5.8, loc="upper left"); a.set_xlabel("MODIS WDRVI, tower pixel"); a.set_ylabel("measured green LAI"); a.tick_params(labelsize=7); panel(a, "a", x=-.22, y=1.04)
for j, (img, s, tw) in enumerate(((rot2, "US-Ne2 grid", json.loads(str(np.load(f"{L}/cube_US-Ne2.npz")["towers"]))), (rot3, "US-Ne3 grid", json.loads(str(np.load(f"{L}/cube_US-Ne3.npz")["towers"]))))):
    a = f.add_subplot(gs[j + 1]); hm = a.imshow(img, cmap="RdBu_r", vmin=-.6, vmax=.6)
    for t, p in tw.items():
        if p: a.plot(p[1], p[0], "k^", ms=6, mfc="none", mew=1.2); a.text(p[1] + .8, p[0] - .8, t[3:], fontsize=6.5, weight="bold")
    a.set_title(s, fontsize=7); a.set_xticks([]); a.set_yticks([]); panel(a, "bc"[j], x=-.08, y=1.04)
    if j == 1: plt.colorbar(hm, ax=a, shrink=.8, label="maize $-$ soybean WDRVI")
save(f, "FigS6_lai_calibration")
# S7 boundary-layer: replay, evaluation, sensitivity shifts
f = plt.figure(figsize=(7.2, 2.5)); gs = f.add_gridspec(1, 3, wspace=.5, width_ratios=[.8, 1, 1.4])
a = f.add_subplot(gs[0]); RP = B["replay"]
vals = [("campaign", B["contrasts_ri031"]["maize"]["dh_daymean"] - B["contrasts_ri031"]["soy"]["dh_daymean"], None), ("replay\ncomposite", RP["composite"]["crop_difference_dh"][0], RP["composite"]["crop_difference_dh"]), ("replay\nsampled", RP["random"]["crop_difference_dh"][0], RP["random"]["crop_difference_dh"])]
for i, (lab, m, ci) in enumerate(vals):
    a.bar(i, m, width=.55, color=[GY, "#4a7fb5", "#4a7fb5"][i])
    if ci: a.errorbar(i, m, yerr=[[m - ci[1]], [ci[2] - m]], color="k", capsize=2, lw=.8)
a.set_xticks(range(3)); a.set_xticklabels([v[0] for v in vals], fontsize=5.6); a.axhline(0, color="k", lw=.7); a.set_ylabel("maize $-$ soybean $\\Delta h$ (m)", fontsize=7); a.tick_params(labelsize=7); panel(a, "a", x=-.45, y=1.04)
a = f.add_subplot(gs[1]); OBS = pd.read_csv(V1REF + "/validation_evening.csv")[["date", "h_obs"]]; e = D.merge(OBS, on="date"); e["h_mod"] = (e.h_Ne2 + e.h_Ne3) / 2
a.scatter(e.h_obs, e.h_mod, s=4, color=".35", alpha=.5, lw=0); a.plot([0, 3500], [0, 3500], "k--", lw=.7); a.set_xlabel("observed $h$, 00 UTC sounding (m)"); a.set_ylabel("modelled $h$, 18 LST (m)"); a.tick_params(labelsize=7); panel(a, "b", x=-.33, y=1.04)
a = f.add_subplot(gs[2]); SE = B["sensitivity"]
order = [("ri024", "Ri 0.24"), ("ri039", "Ri 0.39"), ("beta01", "$\\beta$ 0.1"), ("beta03", "$\\beta$ 0.3"), ("divU5", "div$U$"), ("cu", "cumulus"), ("closure", "closure"), ("noise1", "noise 1"), ("noise2", "noise 2"), ("noise3", "noise 3")]
x = np.arange(len(order)); a.bar(x - .2, [SE[k]["shift_h"] for k, _ in order], width=.38, color=".6", label="absolute $h$ at US-Ne2"); a.bar(x + .2, [SE[k]["shift_dh"] for k, _ in order], width=.38, color=DK, label="contrast $\\Delta h$")
a.axhline(0, color="k", lw=.7); a.set_xticks(x); a.set_xticklabels([l for _, l in order], fontsize=6, rotation=30, ha="right"); a.set_ylabel("shift from Ri 0.31 (m)", fontsize=7); a.legend(frameon=False, fontsize=5.8, loc="upper left"); a.tick_params(labelsize=7); panel(a, "c", x=-.20, y=1.04)
save(f, "FigS7_boundarylayer")
print("figures:", sorted(x for x in os.listdir(FIG) if x.endswith(".pdf")))
