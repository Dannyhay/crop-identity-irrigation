"""Companion study, part 2: link contrasts, network similarity and the dryness panel from the PCMCI+ runs.
Reads results/pcmci/networks_<tag>.json and siteyear_links_<tag>.csv; writes results/pcmci/panel_<tag>.json."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "surface"))
from r1_common import boot, boot_diff, rng
TAG = os.environ.get("PCMCI_TAG", "base"); OUT = RES_PCMCI + ""
NET = json.load(open(f"{OUT}/networks_{TAG}.json")); SY = pd.read_csv(f"{OUT}/siteyear_links_{TAG}.csv")
NODES = ["Rg", "Ta", "VPD", "H", "LE", "NEE", "SWC"]; TAU = len(NET["irr_maize"]["val_matrix"][0][0]) - 1
Z = pd.read_csv(RESULTS + "/dryness.csv").set_index("time")["zroot"]      # rainfed-field root-zone dryness z-score by year
KEY = ["Rg>LE@0", "Rg>H@0", "Rg>VPD@0", "Ta>VPD@0", "Ta>H@0", "Ta>LE@0", "VPD>H@0", "VPD>LE@0", "H>LE@0", "LE>NEE@0", "H>NEE@0", "LE>SWC@0", "VPD>SWC@0",
       "SWC>LE@1", "SWC>H@1", "SWC>NEE@1", "LE>SWC@1", "Ta>LE@1", "VPD>LE@1", "H>LE@1", "LE>H@1", "NEE>H@1"]
P = {"tag": TAG}

# ---------------- 1. link contrasts: irrigated minus rainfed by crop, paired by year ----------------
def paired(crop, key):
    a = SY[SY.cls == f"irr_{crop}"].set_index("year")[key]; b = SY[SY.cls == f"rain_{crop}"].set_index("year")[key]
    ix = a.index.intersection(b.index); return (a.loc[ix] - b.loc[ix]).values, a.loc[ix].values, b.loc[ix].values
LC = {}
print("LINK CONTRASTS (per-site-year partial correlations; irrigated - rainfed, year bootstrap)")
print("  %-11s %-26s %-26s %-26s %-26s | %-24s" % ("link", "irr maize", "rain maize", "irr soy", "rain soy", "interaction"))
for key in KEY:
    o = {}
    for crop in ("maize", "soy"):
        dlt, a, b = paired(crop, key)
        o[crop] = {"irr": boot(a), "rain": boot(b), "irr_minus_rain": boot(dlt), "n": int(len(dlt))}
    o["interaction"] = boot_diff(paired("maize", key)[0], paired("soy", key)[0])
    # replicate floor: Ne1 maize minus Ne2 maize in common years
    a1 = SY[SY.cls == "irr_maize_Ne1"].set_index("year")[key]; a2 = SY[SY.cls == "irr_maize"].set_index("year")[key]
    ix = a1.index.intersection(a2.index); o["Ne1_minus_Ne2_maize"] = boot((a1.loc[ix] - a2.loc[ix]).values); o["Ne1_minus_Ne2_n"] = int(len(ix))
    LC[key] = o
    f = lambda v: "%+.2f [%+.2f,%+.2f]" % tuple(v[:3])
    print("  %-11s %-26s %-26s %-26s %-26s | %-24s  floor %s" % (key, f(o["maize"]["irr"]), f(o["maize"]["rain"]), f(o["soy"]["irr"]), f(o["soy"]["rain"]), f(o["interaction"]), f(o["Ne1_minus_Ne2_maize"])))
P["link_contrasts"] = LC

# ---------------- 2. network similarity between classes ----------------
def vec(cls, what="val"):
    V = np.array(NET[cls]["val_matrix"]); out = []
    for i in range(7):
        for j in range(7):
            for t in range(TAU + 1):
                if t == 0 and i >= j: continue
                if i == j: continue                         # drop autodependencies
                out.append(V[i, j, t])
    return np.array(out)
def linkset(cls):
    return set((l["src"], l["dst"], l["tau"]) if not (l["tau"] == 0 and NODES.index(l["src"]) > NODES.index(l["dst"])) else (l["dst"], l["src"], 0) for l in NET[cls]["links"])
CL = ["irr_maize", "rain_maize", "irr_soy", "rain_soy", "irr_maize_Ne1"]
SIM = {"pearson": {}, "jaccard": {}}
for a in CL:
    for b in CL:
        if a >= b: continue
        SIM["pearson"][f"{a}|{b}"] = float(np.corrcoef(vec(a), vec(b))[0, 1])
        la, lb = linkset(a), linkset(b); SIM["jaccard"][f"{a}|{b}"] = float(len(la & lb) / len(la | lb))
P["similarity"] = SIM
print("\nNETWORK SIMILARITY (Pearson r of partial-correlation vectors / Jaccard of FDR links)")
for k in SIM["pearson"]: print("  %-30s r=%.2f  J=%.2f" % (k, SIM["pearson"][k], SIM["jaccard"][k]))
# site-year-level similarity distributions: within class vs between classes (uses per-site-year val vectors)
def syvec(row):
    return np.array([row[k] for k in SY.columns if ">" in k and not k.startswith("g:") and k.split(">")[0] != k.split(">")[1].split("@")[0]])
SV = {r.cls + "_" + str(r.year): syvec(r) for _, r in SY.iterrows()}
def sim_dist(ca, cb, same=False):
    ka = [k for k in SV if k.startswith(ca + "_")]; kb = [k for k in SV if k.startswith(cb + "_")]; out = []
    for i, x in enumerate(ka):
        for j, y in enumerate(kb):
            if same and j <= i: continue
            out.append(np.corrcoef(SV[x], SV[y])[0, 1])
    return np.array(out)
SD = {}
for a, b, same in (("irr_maize", "irr_maize", True), ("rain_maize", "rain_maize", True), ("irr_soy", "irr_soy", True), ("rain_soy", "rain_soy", True),
                   ("irr_maize", "rain_maize", False), ("irr_soy", "rain_soy", False), ("irr_maize", "irr_soy", False), ("rain_maize", "rain_soy", False),
                   ("irr_maize", "irr_maize_Ne1", False), ("irr_maize", "rain_soy", False), ("rain_maize", "irr_soy", False)):
    v = sim_dist(a, b, same); SD[f"{a}|{b}"] = {"mean": float(v.mean()), "sd": float(v.std()), "n_pairs": int(len(v))}
P["siteyear_similarity"] = SD
print("\nSITE-YEAR SIMILARITY (mean r between site-year networks)")
for k, v in SD.items(): print("  %-30s %.2f (sd %.2f, %d pairs)" % (k, v["mean"], v["sd"], v["n_pairs"]))

# ---------------- 3. dryness panel: link strength vs the summer's dryness ----------------
SY["zroot"] = SY.year.map(Z)
DP = {}
print("\nDRYNESS PANEL (slope of link strength per unit rainfed root-zone dryness z-score; negative z = dry)")
for key in ["Rg>LE@0", "Rg>H@0", "Ta>H@0", "VPD>LE@0", "LE>SWC@0", "SWC>LE@1", "LE>NEE@0", "LE>SWC@1"]:
    o = {}
    for cls in ("irr_maize", "rain_maize", "irr_soy", "rain_soy"):
        g = SY[SY.cls == cls].dropna(subset=[key, "zroot"])
        b = np.polyfit(g.zroot, g[key], 1)[0]; bs = []
        for _ in range(2000):
            i = rng().integers(0, len(g), len(g))
            if g.zroot.values[i].std() > 0: bs.append(np.polyfit(g.zroot.values[i], g[key].values[i], 1)[0])
        dry = g[g.zroot < 0][key].values; wet = g[g.zroot >= 0][key].values
        o[cls] = {"slope": float(b), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], "n": int(len(g)),
                  "dry_years": boot(dry), "wet_years": boot(wet), "n_dry": int(len(dry)), "n_wet": int(len(wet))}
    DP[key] = o
    print("  %-10s " % key + "  ".join("%s %+.2f [%+.2f,%+.2f] dry %+.2f wet %+.2f" % (c, o[c]["slope"], *o[c]["ci"], o[c]["dry_years"][0], o[c]["wet_years"][0]) for c in o))
P["dryness_panel"] = DP
P["n_siteyears"] = SY.groupby("cls").size().to_dict()
json.dump(P, open(f"{OUT}/panel_{TAG}.json", "w"), indent=1, default=float)
