"""Fig. 6: vector conceptual summary (matplotlib), drawn from the saved results so every annotated value is traceable."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon, Circle
R = RESULTS + ""; FIG = FIGURES + ""
S = json.load(open(f"{R}/surface.json")); B = json.load(open(f"{R}/bl.json"))
MZ, SY, RED, SKY, SOILW, SOILD = "#1b6ca8", "#c2701c", "#8c3b3b", "#dbe9f4", "#5a3e2b", "#b89b7a"
plt.rcParams.update({"font.size": 7, "font.family": "serif", "pdf.fonttype": 42})
f, axs = plt.subplots(1, 3, figsize=(7.4, 3.5), gridspec_kw=dict(width_ratios=[1.25, 1.25, 1.0], wspace=.08))
for a in axs: a.set_xlim(0, 10); a.set_ylim(0, 10.6); a.axis("off")


def field(a, x, y, w, crop, irrigated, h_canopy, n_override=None):
    a.add_patch(Rectangle((x, y), w, .5, fc=SOILW if irrigated else SOILD, ec="none"))
    col = MZ if crop == "maize" else SY
    n = (7 if irrigated else 5) if crop == "maize" else 9
    if n_override: n = n_override
    for k in range(n):
        xx = x + .15 + k * (w - .3) / (n - 1)
        if crop == "maize": a.plot([xx, xx], [y + .5, y + .5 + h_canopy], color=col, lw=1.4); a.plot([xx - .15, xx, xx + .15], [y + .5 + h_canopy * .55, y + .5 + h_canopy * .7, y + .5 + h_canopy * .5], color=col, lw=.9)
        else: a.add_patch(Circle((xx, y + .5 + h_canopy * .5), h_canopy * .45, fc=col, ec="none", alpha=.9))
    if irrigated:
        a.plot([x + w * .5, x + w * .5], [y + .5, y + 2.1], color=".35", lw=.8); a.plot([x + w * .15, x + w * .85], [y + 2.1, y + 2.1], color=".35", lw=.8)
        for xx in np.linspace(x + w * .2, x + w * .8, 4): a.plot([xx, xx - .08], [y + 2.1, y + 1.85], color="#4a7fb5", lw=.6)


def arrows(a, x, y, le, h, hdown=False):
    """le, h: relative widths 0.3-1.6"""
    a.add_patch(FancyArrowPatch((x - .45, y), (x - .45, y + .5 + 1.1 * le), arrowstyle="simple", mutation_scale=7 + 7 * le, color=MZ if False else "#2b7bba", lw=0, alpha=.9))
    y0, y1 = (y + .5 + 1.0 * h, y) if hdown else (y, y + .5 + 1.0 * h)
    a.add_patch(FancyArrowPatch((x + .45, y0), (x + .45, y1), arrowstyle="simple", mutation_scale=6 + 6 * h, color=RED, lw=0, alpha=.9))


# ---------- (a) ordinary day ----------
a = axs[0]; a.text(0, 10.5, "(a) ordinary July$-$August day", fontsize=7.5, fontweight="bold", va="top")
a.text(2.2, 9.1, "irrigated", ha="center", fontsize=6.5); a.text(7.0, 9.1, "rainfed", ha="center", fontsize=6.5)
for (x, irr) in ((.6, True), (5.4, False)):
    field(a, x, 5.0, 3.4, "maize", irr, 1.25); arrows(a, x + 1.7, 7.0, 1.3 if irr else .75, .4 if irr else .9)
    field(a, x, .6, 3.4, "soy", irr, .6); arrows(a, x + 1.7, 1.9, .65, .8)
a.text(.1, 6.2, "maize", rotation=90, va="center", fontsize=6.5, color=MZ); a.text(.1, 1.5, "soybean", rotation=90, va="center", fontsize=6.5, color=SY)
cf = S["crop_by_field"]; ct2 = S["conditional_deseasonalised"]
a.annotate("", xy=(3.4, 7.6), xytext=(6.0, 7.6), arrowprops=dict(arrowstyle="<->", color=".2", lw=.7))
a.text(4.7, 7.75, "$\\Delta LE$ $\\approx$ +%.0f W m$^{-2}$\neven when the rainfed\nsoil is wet" % ct2["maize"]["wettest"]["dLE"][0], ha="center", va="bottom", fontsize=5.2)
a.annotate("", xy=(3.4, 2.9), xytext=(6.0, 2.9), arrowprops=dict(arrowstyle="<->", color=".2", lw=.7))
a.text(4.7, 3.05, "$\\Delta LE$ $\\approx$ 0 when wet", ha="center", va="bottom", fontsize=5.2)
la = S["leaf_area"]["extended"]
a.text(4.7, 4.55, "$\\Delta$LAI %+.1f (maize) vs %+.1f (soybean):\nleaf area explains up to about half\nof the crop difference" % (la["dLAI maize"][0], la["dLAI soy"][0]), ha="center", va="center", fontsize=5.0, color=".25")
a.text(5.0, -0.35, "irrigation amplifies the maize$-$soybean\ndifference %.1f$\\times$" % cf["LE_amplification_ratio"]["point"], ha="center", va="top", fontsize=5.4, style="italic")


# ---------- (b) compound day ----------
a = axs[1]; a.text(0, 10.5, "(b) compound hot$-$dry day", fontsize=7.5, fontweight="bold", va="top")
a.add_patch(Circle((9.3, 9.2), .4, fc="#e8b04a", ec="none")); a.text(2.2, 9.1, "irrigated", ha="center", fontsize=6.5); a.text(7.0, 9.1, "rainfed", ha="center", fontsize=6.5)
cp = S["compound"]["hot_top20pct_median_JA"]
for (x, irr) in ((.6, True), (5.4, False)):
    field(a, x, 5.0, 3.4, "maize", irr, 1.25); arrows(a, x + 1.7, 7.0, 1.6 if irr else .8, .5 if irr else .8, hdown=irr)
    field(a, x, .6, 3.4, "soy", irr, .6); arrows(a, x + 1.7, 1.9, 1.5 if irr else .7, .4 if irr else .8, hdown=irr)
    if not irr:
        for xx in np.linspace(x + .3, x + 3.1, 6): a.plot([xx, xx + .12, xx - .05], [5.0, 5.2, 5.4], color=".25", lw=.5); a.plot([xx, xx + .12, xx - .05], [.6, .8, 1.0], color=".25", lw=.5)
a.text(0.1, 4.75, "$H<0$, EF$>1$ at both irrigated fields", ha="left", va="center", fontsize=5.2, color=RED)
a.annotate("", xy=(3.4, 7.6), xytext=(6.0, 7.6), arrowprops=dict(arrowstyle="<->", color=".2", lw=.7))
a.text(4.7, 7.75, "$\\Delta LE$ +%.0f W m$^{-2}$\nsynergy +%.0f W m$^{-2}$" % (cp["maize"]["dle"]["hot_dry"][0], cp["maize"]["dle"]["reg"]["synergy"][0]), ha="center", va="bottom", fontsize=5.2)
a.annotate("", xy=(3.4, 2.9), xytext=(6.0, 2.9), arrowprops=dict(arrowstyle="<->", color=".2", lw=.7))
a.text(4.7, 3.05, "$\\Delta LE$ +%.0f W m$^{-2}$, additive" % cp["soy"]["dle"]["hot_dry"][0], ha="center", va="bottom", fontsize=5.2)
a.text(5.0, -0.35, "crop identity sets the ordinary-day response;\nwater supply dominates under compound stress", ha="center", va="top", fontsize=5.4, style="italic")

# ---------- (c) boundary layer ----------
a = axs[2]; a.text(0, 10.5, "(c) mixed layer, maize fluxes,\n     shared morning sounding", fontsize=7.5, fontweight="bold", va="top")
c0 = B["contrasts_ri031"]["maize"]
# columns: irrigated (left) and rainfed (right); heights in arbitrary units scaled from mean states if available
G = 2.3; U = 300.                                   # ground line and metres per unit; rainfed heights illustrative, contrasts to scale
h_r, h_i = G + 1750 / U, G + (1750 + c0["dh"][0]) / U
lcl_r, lcl_i = G + 1500 / U, G + (1500 + c0["dlcl"][0]) / U
for x, h, lcl, col, lab in ((1.0, h_i, lcl_i, "#cfe3f2", "irrigated"), (5.6, h_r, lcl_r, "#eef2f5", "rainfed")):
    a.add_patch(Rectangle((x, G), 3.4, h - G, fc=col, ec="none"))
    a.plot([x, x + 3.4], [h, h], color=".2", lw=1.1); a.text(x + 3.45, h, "$h$", va="center", fontsize=6)
    a.plot([x, x + 3.4], [lcl, lcl], color=MZ, lw=1.0, ls="--"); a.text(x + 3.45, lcl, "LCL", va="center", fontsize=6, color=MZ)
    if h > lcl: a.add_patch(Rectangle((x, lcl), 3.4, h - lcl, fc=MZ, ec="none", alpha=.18))
    field(a, x, 1.0, 3.4, "maize", lab == "irrigated", .55); a.text(x + 1.7, .35, lab, ha="center", fontsize=6)
a.plot([1.0, 9.0], [G, G], color=".4", lw=.6, ls=":"); a.text(5.0, G + .12, "same 06:00 LST profile", ha="center", fontsize=5.2, color=".3")
a.annotate("", xy=(4.9, h_i), xytext=(4.9, h_r), arrowprops=dict(arrowstyle="->", color=".2", lw=.7)); a.text(4.95, (h_i + h_r) / 2, "%+.0f m" % c0["dh"][0], fontsize=5.4, va="center")
a.annotate("", xy=(5.3, lcl_i), xytext=(5.3, lcl_r), arrowprops=dict(arrowstyle="->", color=MZ, lw=.7)); a.text(5.35, (lcl_i + lcl_r) / 2, "%+.0f m" % c0["dlcl"][0], fontsize=5.4, color=MZ, va="center")
a.text(2.7, (h_i + lcl_i) / 2, "margin\n%+.0f m" % c0["dmargin"][0], ha="center", va="center", fontsize=5.4)
a.text(2.7, h_i + .3, "moister, cooler", ha="center", fontsize=5.4, color=MZ)
a.text(5.0, -0.35, "heights illustrative, contrasts to scale;\nsoybean: small, uncertain", ha="center", va="top", fontsize=5.4, style="italic")
f.savefig(f"{FIG}/Fig6_schematic.pdf", bbox_inches="tight"); f.savefig(f"{FIG}/Fig6_schematic.png", bbox_inches="tight", dpi=300); print("saved")
