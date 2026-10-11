"""Supplementary Table S13: clear-sky sensitivity of the prescribed-flux contrasts, on the exact day set the
manuscript uses (R1 campaign, config ri031, physically-plausible screen applied).

Screen in the paper: daily clearness index kt > 0.62 and hourly-clearness s.d. < 0.14,
kt averaged over the two rotation fields (r1_bl_manifest.py).  Here the kt threshold
is tightened with the s.d. condition kept.  Contrast = US-Ne2 minus US-Ne3, mean of
yearly means, 95% year-bootstrap interval; crop difference resampled within crop.
"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import pandas as pd, numpy as np
rng = np.random.default_rng(7); NB = 5000

camp = pd.read_csv(WORK + '/r1_campaign.csv', parse_dates=['date'])
scr = pd.read_csv(WORK + '/screened_runs.csv', parse_dates=['date'])
man = pd.read_csv(WORK + '/class4gl_manifest.csv', parse_dates=['date'])

r = camp[camp.config == 'ri031'].copy()
bad = set(scr.loc[scr.config == 'ri031', 'date'])
r = r[~r.date.isin(bad)]
r = r.merge(man[['date', 'kt']], on='date', how='left')
assert r.kt.notna().all()
r['dh'] = r.h_Ne2 - r.h_Ne3; r['dq'] = r.q_Ne2 - r.q_Ne3; r['dth'] = r.theta_Ne2 - r.theta_Ne3
r['dmargin'] = r.margin_Ne2 - r.margin_Ne3
r['net_cross'] = ((r.cross_Ne2 & ~r.cross_Ne3).astype(float) - (r.cross_Ne3 & ~r.cross_Ne2).astype(float)) * 100
r['dLE'] = r.LE_mid_Ne2 - r.LE_mid_Ne3

def ym(sub, col): return sub.groupby('year')[col].mean().to_numpy()
def boot(sub, col):
    v = ym(sub, col); d = rng.integers(0, len(v), (NB, len(v))); reps = v[d].mean(1)
    return v.mean(), np.percentile(reps, 2.5), np.percentile(reps, 97.5)
def cdiff(sub, col):
    reps = {}; est = {}
    for c in ('maize', 'soy'):
        v = ym(sub[sub.crop == c], col); d = rng.integers(0, len(v), (NB, len(v))); reps[c] = v[d].mean(1); est[c] = v.mean()
    dd = reps['maize'] - reps['soy']
    return est['maize'] - est['soy'], np.percentile(dd, 2.5), np.percentile(dd, 97.5)

print(f'paper day set: {len(r)} days  maize {(r.crop=="maize").sum()}  soybean {(r.crop=="soy").sum()}\n')
VARS = [('dh', 'dh (m)', 0), ('dq', 'dq (g/kg)', 2), ('dth', 'dtheta (K)', 2),
        ('dmargin', 'd(h-LCL) (m)', 0), ('net_cross', 'net crossing (pp)', 1), ('dLE', 'midday dLE (W/m2)', 1)]
rows = []
for label, kt in [('kt > 0.62 (paper)', 0.62), ('kt > 0.66', 0.66), ('kt > 0.70', 0.70), ('kt > 0.72', 0.72), ('kt > 0.74', 0.74)]:
    s = r[r.kt > kt]
    nm, ns = (s.crop == 'maize').sum(), (s.crop == 'soy').sum()
    print(f'== {label}: maize {nm} d / {s[s.crop=="maize"].year.nunique()} yr, soybean {ns} d / {s[s.crop=="soy"].year.nunique()} yr')
    for col, name, dp in VARS:
        m = boot(s[s.crop == 'maize'], col); so = boot(s[s.crop == 'soy'], col); d = cdiff(s, col)
        print(f'  {name:<20} maize {m[0]:>7.{dp}f} [{m[1]:>6.{dp}f},{m[2]:>6.{dp}f}]  soy {so[0]:>7.{dp}f} [{so[1]:>6.{dp}f},{so[2]:>6.{dp}f}]  diff {d[0]:>7.{dp}f} [{d[1]:>6.{dp}f},{d[2]:>6.{dp}f}]')
        rows.append(dict(screen=label, n_maize=nm, n_soy=ns, var=name, maize=m[0], maize_lo=m[1], maize_hi=m[2],
                         soy=so[0], soy_lo=so[1], soy_hi=so[2], diff=d[0], diff_lo=d[1], diff_hi=d[2]))
    # crossing as in the manuscript: pooled fraction of selected days (Fig. 5e), no interval
    pm, ps = s[s.crop == 'maize'], s[s.crop == 'soy']
    cm = 100 * (pm.cross_Ne2.mean() - pm.cross_Ne3.mean()); cs = 100 * (ps.cross_Ne2.mean() - ps.cross_Ne3.mean())
    print(f'  {"net crossing, pooled (pp)":<20} maize {cm:>7.1f}  soy {cs:>7.1f}  diff {cm-cs:>7.1f}')
    rows.append(dict(screen=label, n_maize=nm, n_soy=ns, var='net crossing, pooled (pp)', maize=cm, soy=cs, diff=cm - cs))
    print()
pd.DataFrame(rows).round(2).to_csv(RESULTS + '/clearsky_sensitivity.csv', index=False)
