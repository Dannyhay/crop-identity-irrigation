"""Causal-network analysis of the Mead triad with PCMCI+ (companion study, part 1).

Design
- Nodes: Krich et al. (2021)'s six (Rg, Ta, VPD, H, LE, NEE) plus the rainfed-relevant node they omitted,
  root-zone soil-water storage (0-125 cm). Daily midday (11-15 LST) means of MEASURED hours only
  (LE, H and NEE with QC = 0; gap-filled hours would manufacture the Rg/Ta/VPD -> flux links being tested).
  A day needs >= 3 measured midday hours; otherwise the fluxes are missing for that day.
- Sample unit: site-year, June-August (~92 days). Each site-year is linearly detrended and standardised so a
  shared within-summer trend (canopy development, seasonal drying) does not pass as a link; the day-to-day
  variability (dry spells, rain pulses, synoptic heat) is what remains. A no-detrend sensitivity is run.
- Classes: {US-Ne2 irrigated, US-Ne3 rainfed} x {maize, soybean} on the crop-matched Ne2/Ne3 years used in
  the manuscript (matched days so both fields see the same calendar), plus US-Ne1 maize as an irrigated replicate.
- Estimation: PCMCI+ with partial correlation, tau_max = 3 d, pc_alpha = 0.01; class networks pool site-years
  with tigramite's multiple-dataset mode; links reported at FDR 0.05. Per-site-year runs give link strengths
  for a panel against crop, treatment and the summer's dryness.
Outputs: results/pcmci/*.json, *.csv
"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, sys, json, warnings, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "surface"))
from r1_common import load, midday, matched, crop_years, annual, YEARS, rng, boot, boot_diff, S
from crop_table import croplab
import tigramite.data_processing as pp
from tigramite.pcmci import PCMCI
from tigramite.independence_tests.parcorr import ParCorr
warnings.filterwarnings("ignore")
OUT = RES_PCMCI + ""; os.makedirs(OUT, exist_ok=True)
NODES = ["Rg", "Ta", "VPD", "H", "LE", "NEE", "SWC"]
COLS = {"Rg": "SW_IN_F", "Ta": "TA_F", "VPD": "VPD_F", "H": "H_F_MDS", "LE": "LE_F_MDS", "NEE": "NEE_meas", "SWC": "Sroot"}
TAU = int(os.environ.get("PCMCI_TAU", 3)); DETREND = os.environ.get("PCMCI_DETREND", "1") == "1"
MONTHS = tuple(int(m) for m in os.environ.get("PCMCI_MONTHS", "6,7,8").split(","))
NEEVAR = os.environ.get("PCMCI_NEE", "NEE_meas"); COLS["NEE"] = NEEVAR
TAG = os.environ.get("PCMCI_TAG", "base"); REGIME = os.environ.get("PCMCI_REGIME", "")   # "", "dry" or "wet"
PC_ALPHA = 0.01; ALPHA = 0.05

# ---------------- daily table ----------------
d = load()
def daily_site(df, keep_dates=None):
    """daily midday means; met and SWC from all midday hours (continuous), fluxes from measured hours only"""
    x = df[(df.month.isin(MONTHS)) & (df.hour.between(11, 15)) & (df.SW_IN_F > 50)].copy(); x["date"] = x.time.dt.normalize()
    met = x.groupby("date")[[COLS["Rg"], COLS["Ta"], COLS["VPD"], COLS["SWC"]]].mean()
    fl = x[(x.LE_F_MDS_QC == 0) & (x.H_F_MDS_QC == 0)]
    n = fl.groupby("date").size()
    flx = fl.groupby("date")[["LE_F_MDS", "H_F_MDS"]].mean(); flx = flx[n.reindex(flx.index) >= 3]
    nee = x[x.NEE_VUT_REF_QC == 0].groupby("date")["NEE_VUT_REF"].agg(["mean", "size"]) if NEEVAR == "NEE_meas" else x.groupby("date")[NEEVAR].agg(["mean", "size"])
    nee = nee[nee["size"] >= 3]["mean"].rename("NEE")
    out = met.join(flx).join(nee)
    out.columns = ["Rg", "Ta", "VPD", "SWC", "LE", "H", "NEE"]; out = out[NODES]
    if keep_dates is not None: out = out[out.index.isin(keep_dates)]
    out["year"] = out.index.year
    return out
p = {s: midday(v) for s, v in d.items()}
A, B = matched(p["US-Ne2"], p["US-Ne3"])
used = {c: annual(A, B, crop_years("US-Ne2", "US-Ne3", c), "LE_F_MDS")[1] for c in ("maize", "soy")}
common = set(A.date.unique())
D = {"US-Ne2": daily_site(d["US-Ne2"], common), "US-Ne3": daily_site(d["US-Ne3"], common), "US-Ne1": daily_site(d["US-Ne1"])}
# classes: site-years
CLASSES = {"irr_maize": [("US-Ne2", y) for y in used["maize"]], "rain_maize": [("US-Ne3", y) for y in used["maize"]],
           "irr_soy": [("US-Ne2", y) for y in used["soy"]], "rain_soy": [("US-Ne3", y) for y in used["soy"]],
           "irr_maize_Ne1": [("US-Ne1", y) for y in YEARS if croplab("US-Ne1", y)[0] == "maize" and y in D["US-Ne1"].year.unique()]}


# regime days: rainfed-field root-zone storage minus its day-of-year climatology (all years), pooled median split
_dayS = D["US-Ne3"].SWC.copy(); _clim = pd.DataFrame({"s": _dayS.values, "doy": _dayS.index.dayofyear}).groupby("doy").s.mean().reindex(range(140, 260)).interpolate().rolling(15, center=True, min_periods=1).mean()
_anom = _dayS - pd.Series(_dayS.index.dayofyear, index=_dayS.index).map(_clim)
_med = _anom[_anom.index.year.isin(used["maize"] + used["soy"])].median()
DRYDAYS = set(_anom[_anom < _med].index); WETDAYS = set(_anom[_anom >= _med].index)


def prep(site, year):
    x = D[site][D[site].year == year][NODES].copy()
    # full daily index across the season so lags are calendar days; missing -> flag
    idx = pd.date_range(x.index.min(), x.index.max(), freq="D"); x = x.reindex(idx)
    if len(x) < 40 or x.LE.notna().sum() < 30: return None
    t = np.arange(len(x))
    for c in NODES:
        v = x[c].values.astype(float); ok = ~np.isnan(v)
        if ok.sum() < 20: return None
        if DETREND:
            b = np.polyfit(t[ok], v[ok], 1); v = v - np.polyval(b, t)
        v = (v - np.nanmean(v)) / np.nanstd(v); x[c] = v
    if REGIME:
        keep = x.index.isin(DRYDAYS if REGIME == "dry" else WETDAYS)
        x["mask"] = (~keep).astype(int)          # 1 = masked out (sample not used as target)
    return x


def assumptions(tau_max):
    """background knowledge: incoming shortwave is exogenous to the field (no link into Rg from any other node);
    everything else is left to the algorithm"""
    N = len(NODES); iRg = NODES.index("Rg"); la = {}
    for j in range(N):
        la[j] = {}
        for i in range(N):
            for tau in range(tau_max + 1):
                if tau == 0 and i == j: continue
                if j == iRg and i != iRg: continue                  # nothing drives Rg
                if tau == 0 and i == iRg: la[j][(i, 0)] = "-?>"     # Rg may drive others contemporaneously, oriented
                elif tau == 0: la[j][(i, 0)] = "o?o"
                else: la[j][(i, -tau)] = "-?>"
    return la


def run_pcmci(arrs, tau_max=TAU):
    """arrs: dict of (T, N) arrays with NaN for missing; returns pcmci object and results"""
    data = {k: np.where(np.isnan(v[:, :len(NODES)]), 999., v[:, :len(NODES)]) for k, v in arrs.items()}
    mask = {k: np.repeat(v[:, len(NODES):len(NODES) + 1], len(NODES), axis=1).astype(bool) for k, v in arrs.items()} if REGIME else None
    df = pp.DataFrame(data, mask=mask, var_names=NODES, missing_flag=999., analysis_mode="multiple" if len(data) > 1 else "single")
    pc = PCMCI(dataframe=df, cond_ind_test=ParCorr(significance="analytic", mask_type="y" if REGIME else None), verbosity=0)
    res = pc.run_pcmciplus(tau_min=0, tau_max=tau_max, pc_alpha=PC_ALPHA, link_assumptions=assumptions(tau_max))
    q = pc.get_corrected_pvalues(p_matrix=res["p_matrix"], tau_min=0, tau_max=tau_max, fdr_method="fdr_bh")
    return pc, res, q


def links(res, q, alpha=ALPHA):
    """list of (i -> j, tau, val, q, type) for links in the PCMCI+ graph that pass FDR"""
    out = []
    g = res["graph"]; v = res["val_matrix"]; N = len(NODES)
    for i in range(N):
        for j in range(N):
            for tau in range(TAU + 1):
                if g[i, j, tau] == "" or q[i, j, tau] > alpha: continue
                if tau == 0 and i > j and g[i, j, 0] in ("o-o", "x-x"): continue   # undirected contemporaneous: keep once
                out.append(dict(src=NODES[i], dst=NODES[j], tau=int(tau), val=float(v[i, j, tau]), q=float(q[i, j, tau]), type=g[i, j, tau]))
    return out


# ---------------- class-level networks ----------------
NET, SY = {}, {}
for cls, sy in CLASSES.items():
    arrs = {}
    for s, y in sy:
        x = prep(s, y)
        if x is not None: arrs[f"{s}_{y}"] = x[NODES + (["mask"] if REGIME else [])].values
    if not arrs: continue
    pc, res, q = run_pcmci(arrs)
    NET[cls] = {"n_siteyears": len(arrs), "n_days": int(sum(len(v) for v in arrs.values())), "siteyears": list(arrs),
                "links": links(res, q), "val_matrix": res["val_matrix"].tolist(), "q_matrix": q.tolist(), "graph": res["graph"].tolist()}
    print("CLASS %-14s site-years %2d days %4d  links(FDR<.05) %d" % (cls, len(arrs), NET[cls]["n_days"], len(NET[cls]["links"])))
    for l in sorted(NET[cls]["links"], key=lambda l: -abs(l["val"])):
        print("   %-4s %s %-4s tau %d  r=%+.2f q=%.3f" % (l["src"], l["type"], l["dst"], l["tau"], l["val"], l["q"]))
json.dump(NET, open(f"{OUT}/networks_{TAG}.json", "w"), indent=1)

# ---------------- per-site-year networks (for the panel) ----------------
rows = []
for cls, sy in CLASSES.items():
    for s, y in sy:
        x = prep(s, y)
        if x is None: continue
        if REGIME and (x["mask"] == 0).sum() < 25: continue        # too few regime days in this summer
        try: pc, res, q = run_pcmci({f"{s}_{y}": x[NODES + (["mask"] if REGIME else [])].values})
        except ValueError: continue
        v = res["val_matrix"]; g = res["graph"]
        r = dict(cls=cls, site=s, year=y, crop="maize" if "maize" in cls else "soy", treat="irr" if cls.startswith("irr") else "rain",
                 n_days=int(x.LE.notna().sum()), n_links=int(sum(1 for l in links(res, q))))
        for i, a in enumerate(NODES):
            for j, b in enumerate(NODES):
                if a == b: continue
                for tau in range(TAU + 1):
                    if tau == 0 and i > j: continue           # contemporaneous partial correlation is symmetric
                    r[f"{a}>{b}@{tau}"] = float(v[i, j, tau]); r[f"g:{a}>{b}@{tau}"] = g[i, j, tau]
        rows.append(r)
SYD = pd.DataFrame(rows); SYD.to_csv(f"{OUT}/siteyear_links_{TAG}.csv", index=False)
print("site-years analysed:", SYD.groupby("cls").size().to_dict())
