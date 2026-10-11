"""R1 paired prescribed-flux CLASS cases.

Configuration (all switches explicit; everything else is the pinned CLASS4GL upstream example):
  sw_ml=True  mixed layer on          sw_ls=False land surface off (fluxes prescribed)
  sw_rad=False radiation off           sw_sl=False surface layer off
  sw_wind=True prognostic wind         sw_shearwe=False no shear-driven entrainment
  sw_cu=False  no cumulus scheme in the primary runs (sw_cu=True in a sensitivity set)
  beta=0.2, divU=0, no advection (fixed free troposphere: sw_fixft=False)
  dt=60 s; start 12 UTC = 06 LST (the 12 UTC sounding; releases at 11:00-11:15 UTC); run to 00 UTC = 18 LST.

Forcing: hourly H and LE with ONEFlux QC = 0 (measured), stamped at the interval midpoint (TIMESTAMP_START + 30 min);
converted to kinematic fluxes with hourly air density from TA and PA; gaps of <= 2 h interpolated linearly;
a field-day is usable only if a valid hour exists at or before 07:30 LST and at or after 16:30 LST and no
internal gap exceeds 2 h. np.interp holds the first/last value for at most 30 min at either end.
"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np, pandas as pd, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from class_core import upstream_example, core

CP, LV, RD = 1004.7, 2.45e6, 287.04
IN = os.environ.get("MEAD_INPUTS", WORK + "/inputs")
TSTART_UTC, RUNTIME = 12.0, 12 * 3600
_OBS = {}


def obs(site):
    if site not in _OBS:
        _OBS[site] = pd.read_csv(f"{IN}/{site}_hourly.csv.gz", parse_dates=["time"]).set_index("time")
    return _OBS[site]


def forcing(day, site, scale=1.0, noise=None, rng=None):
    """returns (utc_hours, wtheta, wq, ok, info) for the 06-18 LST window"""
    idx = pd.date_range(pd.Timestamp(day) + pd.Timedelta(hours=5), periods=15, freq="h")   # 05..19 LST starts
    o = obs(site).reindex(idx)
    H = o.H.where(o.H_QC == 0); LE = o.LE.where(o.LE_QC == 0)
    if noise is not None:
        H = H + rng.normal(0, 1, len(H)) * o.H_RANDUNC.fillna(0).values
        LE = LE + rng.normal(0, 1, len(LE)) * o.LE_RANDUNC.fillna(0).values
    if np.ndim(scale) == 0: H, LE = H * scale, LE * scale
    else: H, LE = H * scale[0], LE * scale[1]
    mid_lst = idx.hour.values + 0.5
    rho = (o.PA.values * 1000.) / (RD * (o.TA.values + 273.15))
    rho = np.where(np.isfinite(rho), rho, 1.15)
    wth = H.values / (rho * CP); wq = LE.values / (rho * LV)
    win = (mid_lst >= 6) & (mid_lst <= 18.5)
    good = np.isfinite(wth) & np.isfinite(wq)
    gl = mid_lst[win & good]
    info = {"n_valid": int((win & good).sum())}
    if len(gl) < 2: return None, None, None, False, info
    gaps = np.diff(gl)
    ok = (gl.min() <= 7.5) and (gl.max() >= 16.5) and (gaps.max() <= 3.0 if len(gaps) else False)  # <=2 missing hours
    info.update(first=float(gl.min()), last=float(gl.max()), maxgap=float(gaps.max() - 1 if len(gaps) else 99))
    sel = good & (mid_lst >= 5.5) & (mid_lst <= 18.6)
    return mid_lst[sel] + 6.0, wth[sel], wq[sel], bool(ok), info


class Case(core.model):
    def __init__(self, x, h_utc, wth, wq):
        self._h, self._wth, self._wq = h_utc, wth, wq
        self.elapsed = 0.
        super().__init__(x)

    def run_cumulus(self):
        """Upstream scheme (Neggers et al. 2006; van Stratum et al. 2014) with one numerical guard: when the
        top-of-mixed-layer moisture variance q2_h is non-positive (an inverted moisture jump, dq > 0) the
        upstream code takes the square root of a negative number; here no cloud core is formed instead."""
        if self.wthetav > 0:
            self.q2_h = -(self.wqe + self.wqM) * self.dq * self.h / (self.dz_h * self.wstar)
            self.CO22_h = -(self.wCO2e + self.wCO2M) * self.dCO2 * self.h / (self.dz_h * self.wstar)
        else:
            self.q2_h = 0.; self.CO22_h = 0.
        if not (self.q2_h > 0):
            self.ac = 0.; self.M = 0.; self.wqM = 0.; self.wCO2M = 0.; return
        self.ac = max(0., 0.5 + (0.36 * np.arctan(1.55 * ((self.q - core.qsat(self.T_h, self.P_h)) / self.q2_h ** 0.5))))
        self.M = self.ac * self.wstar
        self.wqM = self.M * self.q2_h ** 0.5
        self.wCO2M = self.M * self.CO22_h ** 0.5 if (self.dCO2 < 0 and self.CO22_h > 0) else 0.

    def timestep(self):
        hr = self.input.tstart + self.elapsed / 3600.
        self.wtheta = float(np.interp(hr, self._h, self._wth))
        self.wq = float(np.interp(hr, self._h, self._wq))
        super().timestep()
        self.elapsed += self.dt


def build(prof, params=None):
    x = upstream_example()
    x.dt, x.tstart, x.runtime = 60., TSTART_UTC, RUNTIME
    x.sw_ml, x.sw_wind, x.sw_rad, x.sw_sl, x.sw_ls, x.sw_shearwe, x.sw_fixft = True, True, False, False, False, False, False
    x.sw_cu = False
    for k in ("h", "theta", "dtheta", "gammatheta", "q", "dq", "gammaq", "u", "du", "gammau", "v", "dv", "gammav", "Ps"):
        setattr(x, k, prof[k])
    x.sp = x.Ps
    if params:
        for k, v in params.items(): setattr(x, k, v)
    return x


VARS = ("h", "theta", "q", "ac", "M", "dz")


def run(prof, h_utc, wth, wq, params=None):
    import warnings, io, contextlib
    m = Case(build(prof, params), h_utc, wth, wq)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            m.run()
    o = m.out
    d = {"utc": np.asarray(o.time, float)}
    for v in VARS:
        a = getattr(o, v, None)
        if a is not None: d[v] = np.asarray(a, float)
    return pd.DataFrame(d)
