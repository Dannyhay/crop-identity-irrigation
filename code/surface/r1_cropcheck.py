"""Flux-based crop classifier, kept ONLY as a consistency check on the documentary manifest.
Features per site-year (JJA, 10-16 LST, SW_IN>200): midday WUE = 44.1*median(GPP_NT)/median(LE), and the
95th percentile of midday GPP_NT. Fisher LDA. Reports (i) leave-one-site-year-out accuracy on 2001-2016,
(ii) held-out-YEAR accuracy on the 2019-2023 documented site-years (trained on 2001-2016 only), and
(iii) agreement with the manifest for every 2017-2024 site-year. Also repeats with GPP_DT for comparison."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import os, json, numpy as np, pandas as pd
W = os.environ.get("MEAD_WORK", WORK + ""); S = ["US-Ne1","US-Ne2","US-Ne3"]
T = pd.read_csv(f"{W}/crop_manifest.csv").set_index(["site","year"])
def features(gpp):
    rows = []
    for s in S:
        v = pd.read_pickle(f"{W}/{s}.pkl")
        g = v[(v.month.isin([6,7,8])) & (v.hour.between(10,16)) & (v.SW_IN_F > 200)]
        for y, x in g.groupby("year"):
            x = x.dropna(subset=[gpp])
            if len(x) < 200: continue
            r = T.loc[(s, y)]
            rows.append(dict(site=s, year=y, gpp95=np.nanpercentile(x[gpp], 95),
                             wue=44.1*np.nanmedian(x[gpp])/np.nanmedian(x.LE_F_MDS),
                             crop=r.crop, source=r.source))
    return pd.DataFrame(rows)
def lda_fit(X, y):
    m0, m1 = X[y==0].mean(0), X[y==1].mean(0)
    Sw = (np.cov(X[y==0].T)*(sum(y==0)-1) + np.cov(X[y==1].T)*(sum(y==1)-1)) / (len(X)-2)
    w = np.linalg.solve(Sw, m1-m0); return w, w@(m0+m1)/2
out = {}
for gpp in ("GPP_NT_VUT_REF", "GPP_DT_VUT_REF"):
    F = features(gpp)
    tr = F[(F.source=="documented") & (F.year<=2016)]
    X = tr[["wue","gpp95"]].values; y = (tr.crop=="maize").values.astype(int)
    loo = 0
    for i in range(len(X)):
        m = np.ones(len(X), bool); m[i] = False; w, c = lda_fit(X[m], y[m]); loo += int((X[i]@w > c) == bool(y[i]))
    w, c = lda_fit(X, y); margin = float(np.min(np.abs(X@w - c)))
    F["score"] = F[["wue","gpp95"]].values@w - c
    F["classifier"] = np.where(F.score > 0, "maize", "soy")
    ho = F[(F.source=="documented") & (F.year>=2019)]
    miss = ho[ho.classifier != ho.crop]
    later = F[F.year >= 2017]
    dis = later[later.classifier != later.crop]
    out[gpp] = dict(n_train=int(len(tr)), loo_correct=int(loo), n_heldout=int(len(ho)),
                    heldout_correct=int((ho.classifier==ho.crop).sum()),
                    heldout_misses=[f"{r.site} {r.year} (documented {r.crop}, classified {r.classifier}, score {r.score:+.1f})" for r in miss.itertuples()],
                    disagreements_2017_2024=[f"{r.site} {r.year} ({r.source} {r.crop}, classified {r.classifier}, score {r.score:+.1f})" for r in dis.itertuples()],
                    margin=margin)
    if gpp == "GPP_NT_VUT_REF":
        F.to_csv(f"{W}/crop_features.csv", index=False)
        F[F.year>=2017][["site","year","crop","source","classifier","score","wue","gpp95"]].to_csv(f"{W}/crop_check.csv", index=False)
json.dump(out, open(f"{W}/crop_check.json","w"), indent=1)
for k, v in out.items():
    print(f"== {k}: LOO {v['loo_correct']}/{v['n_train']}  held-out-year {v['heldout_correct']}/{v['n_heldout']}  margin {v['margin']:.2f}")
    print("   held-out misses:", v["heldout_misses"]); print("   2017-2024 disagreements:", v["disagreements_2017_2024"])
