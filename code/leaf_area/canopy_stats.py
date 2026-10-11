import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, numpy as np, pandas as pd
J = json.load(open(RES_LAI + "/canopy_years.json")); le = {int(k): v for k, v in J["dle_JA"].items()}
rng = np.random.default_rng(1); RES = {}
for mode in ("pure3x3", "tower"):
    D = pd.DataFrame(J[mode]["per_year_irr_minus_rain"]); D["dle"] = D.year.map(le); D = D.dropna(subset=["dle"])
    D["mz"] = (D.crop == "maize").astype(float); R = {}
    for v in ("wdrvi_JA", "wdrvi_int", "evi_JA", "evi_int", "wdrvi_greenup"):
        x = D.dropna(subset=[v])
        def fit(x):
            X0 = np.column_stack([np.ones(len(x)), x.mz]); b0 = np.linalg.lstsq(X0, x.dle, rcond=None)[0]
            X1 = np.column_stack([np.ones(len(x)), x.mz, x[v]]); b1 = np.linalg.lstsq(X1, x.dle, rcond=None)[0]
            cd = x[x.mz == 1][v].mean() - x[x.mz == 0][v].mean()
            r_w = np.corrcoef(x[v] - x.groupby("mz")[v].transform("mean"), x.dle - x.groupby("mz").dle.transform("mean"))[0, 1]
            return np.array([cd, b0[1], b1[1], b1[2], r_w])
        pt = fit(x); bs = []
        for _ in range(4000):
            s = pd.concat([x[x.mz == 1].sample(frac=1, replace=True, random_state=rng.integers(1e9)), x[x.mz == 0].sample(frac=1, replace=True, random_state=rng.integers(1e9))])
            if s[v].std() > 0: bs.append(fit(s))
        bs = np.array(bs); ci = lambda k: [float(pt[k]), float(np.nanpercentile(bs[:, k], 2.5)), float(np.nanpercentile(bs[:, k], 97.5))]
        R[v] = {"crop_diff_in_canopy_contrast": ci(0), "crop_diff_in_dLE": ci(1), "crop_diff_in_dLE_given_canopy": ci(2), "dLE_per_unit_canopy": ci(3),
                "within_crop_r": ci(4), "n_maize": int(x.mz.sum()), "n_soy": int((1 - x.mz).sum()),
                "mean_canopy_contrast": {"maize": float(x[x.mz == 1][v].mean()), "soy": float(x[x.mz == 0][v].mean())}}
        f = lambda a: "%+.3g [%+.3g, %+.3g]" % tuple(a)
        print(f"{mode:8s} {v:14s} canopy contrast maize {R[v]['mean_canopy_contrast']['maize']:+.3f} soy {R[v]['mean_canopy_contrast']['soy']:+.3f} | crop diff {f(ci(0))} | "
              f"dLE crop diff {f(ci(1))} -> given canopy {f(ci(2))} | slope {f(ci(3))} | within-crop r {f(ci(4))}")
    RES[mode] = R
J["stats"] = RES; json.dump(J, open(RES_LAI + "/canopy_years.json", "w"), indent=1, default=float)
