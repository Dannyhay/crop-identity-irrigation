"""Figure for the PCMCI+ companion analysis: key-link strengths by class (July-August), their regime dependence,
and network similarity against the irrigated-replicate floor."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = RES_PCMCI + ""; O = FIG_AUX + ""
NODES = ["Rg", "Ta", "VPD", "H", "LE", "NEE", "SWC"]
CL = ["irr_maize", "rain_maize", "irr_soy", "rain_soy"]; CLAB = ["irrigated\nmaize", "rainfed\nmaize", "irrigated\nsoybean", "rainfed\nsoybean"]
KEYS = [("Rg", "LE", 0), ("VPD", "LE", 0), ("Ta", "LE", 0), ("Rg", "H", 0), ("Ta", "H", 0), ("LE", "NEE", 0), ("LE", "SWC", 1), ("SWC", "LE", 1)]
KLAB = ["Rg → LE", "VPD → LE", "Ta → LE", "Rg → H", "Ta → H", "LE – NEE", "LE → SWC (1 d)", "SWC → LE (1 d)"]
def VQ(tag):
    N = json.load(open(f"{R}/networks_{tag}.json")); return {c: (np.array(N[c]["val_matrix"]), np.array(N[c]["q_matrix"])) for c in N}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(12.5, 4.2)); gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 0.95])

# (a) heatmap July-August
ax = fig.add_subplot(gs[0]); vq = VQ("JA")
M = np.array([[vq[c][0][NODES.index(a), NODES.index(b), t] for c in CL] for a, b, t in KEYS])
Qm = np.array([[vq[c][1][NODES.index(a), NODES.index(b), t] for c in CL] for a, b, t in KEYS])
im = ax.imshow(M, cmap="RdBu_r", vmin=-0.7, vmax=0.7, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax.text(j, i, "%+.2f%s" % (M[i, j], "*" if Qm[i, j] < 0.05 else ""), ha="center", va="center", fontsize=8, color="k" if abs(M[i, j]) < 0.45 else "w")
ax.set_xticks(range(4)); ax.set_xticklabels(CLAB, fontsize=8); ax.set_yticks(range(len(KEYS))); ax.set_yticklabels(KLAB)
ax.set_title("(a) Partial correlation of PCMCI+ links, July–August\n(* passes FDR 0.05; pooled site-years)", fontsize=9, loc="left")
ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)

# (b) regime dependence of VPD -> LE and Rg -> H
ax = fig.add_subplot(gs[1]); vd, vw = VQ("JAdry"), VQ("JAwet")
x = np.arange(4); cols = ["#1B6CA8", "#7FA8C9", "#C2701C", "#E0B088"]
for k, (a, b, mk, lab) in enumerate((("VPD", "LE", "o", "VPD → LE"), ("Rg", "H", "s", "Rg → H"))):
    i, j = NODES.index(a), NODES.index(b)
    dry = [vd[c][0][i, j, 0] for c in CL]; wet = [vw[c][0][i, j, 0] for c in CL]
    for n in range(4):
        ax.plot([x[n] - 0.15 + k * 0.3, x[n] - 0.15 + k * 0.3], [wet[n], dry[n]], color=cols[n], lw=1.2)
        ax.plot(x[n] - 0.15 + k * 0.3, wet[n], marker=mk, color=cols[n], mfc="w", ms=7)
        ax.plot(x[n] - 0.15 + k * 0.3, dry[n], marker=mk, color=cols[n], ms=7)
ax.axhline(0, color="k", lw=0.6); ax.set_xticks(x); ax.set_xticklabels(CLAB, fontsize=8); ax.set_ylabel("Partial correlation")
ax.plot([], [], "o", color="k", mfc="w", label="VPD → LE, wet days"); ax.plot([], [], "o", color="k", label="VPD → LE, dry days")
ax.plot([], [], "s", color="k", mfc="w", label="Rg → H, wet days"); ax.plot([], [], "s", color="k", label="Rg → H, dry days")
ax.legend(frameon=False, fontsize=7.5, loc="upper right", ncol=2)
ax.set_title("(b) Regime dependence: demand coupling of LE and\nradiation control of H by rainfed-field wetness", fontsize=9, loc="left")
ax.set_ylim(-0.15, 0.8)

# (c) similarity (Pearson r of link vectors), with replicate floor
ax = fig.add_subplot(gs[2]); P = json.load(open(f"{R}/panel_JA.json"))["similarity"]["pearson"]
CL5 = CL + ["irr_maize_Ne1"]; L5 = ["irr. maize", "rain. maize", "irr. soy", "rain. soy", "irr. maize (Ne1)"]
S = np.full((5, 5), np.nan)
for i, a in enumerate(CL5):
    for j, b in enumerate(CL5):
        if i == j: S[i, j] = 1
        k = f"{a}|{b}" if f"{a}|{b}" in P else f"{b}|{a}"
        if k in P: S[i, j] = P[k]
im2 = ax.imshow(S, cmap="Greens", vmin=0.6, vmax=1.0)
for i in range(5):
    for j in range(5):
        if i < j: ax.text(j, i, "%.2f" % S[i, j], ha="center", va="center", fontsize=8)
ax.set_xticks(range(5)); ax.set_xticklabels(L5, rotation=35, ha="right", fontsize=7.5); ax.set_yticks(range(5)); ax.set_yticklabels(L5, fontsize=7.5)
ax.set_title("(c) Network similarity (r of link strengths)\nreplicate floor: two irrigated maize fields 0.86", fontsize=9, loc="left")
ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
plt.tight_layout(); plt.savefig(f"{O}/FigD_pcmci.png", dpi=200); plt.savefig(f"{O}/FigD_pcmci.pdf"); print("saved")
