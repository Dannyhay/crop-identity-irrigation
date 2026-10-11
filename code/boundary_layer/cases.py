"""Multi-day, site-identified CLASS4GL cases in two modes:
   'prescribed' — surface turbulent fluxes taken from the tower (sw_ls False)
   'coupled'    — CLASS land-surface scheme, sites differing only in soil water (sw_ls True)
Both share the morning sounding, the shortwave forcing and all non-water parameters.
"""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np, pandas as pd, os, sys
sys.path.insert(0, os.environ.get("MEAD_CLASS", CLASS4GL))
from class_core import upstream_example, core

CP, LV, RD = 1004.7, 2.45e6, 287.04
IN = os.environ.get("MEAD_INPUTS", WORK + "/inputs")
_OBS = {}
def obs(site):
    if site not in _OBS:
        d = pd.read_csv(f"{IN}/{site}_hourly.csv.gz", parse_dates=["time"]).set_index("time")
        _OBS[site] = d
    return _OBS[site]

def clear_sky(utc_hour, doy, lat=41.17, west_lon=96.45):
    dec = .409*np.cos(2*np.pi*(doy-173)/365)
    sine = (np.sin(np.deg2rad(lat))*np.sin(dec)
            - np.cos(np.deg2rad(lat))*np.cos(dec)*np.cos(2*np.pi*np.asarray(utc_hour)/24-np.deg2rad(west_lon)))
    return 1368*(.6+.2*np.maximum(sine,0))*np.maximum(sine,0)

def day_frame(day, sites=("US-Ne2","US-Ne3")):
    """Hourly forcing/verification frame for one day. LST index; utc_hour = LST + 6."""
    idx = pd.date_range(pd.Timestamp(day), periods=24, freq="h")
    f = pd.DataFrame({"time": idx, "utc_hour": np.arange(24)+6.}).set_index("time")
    sw = pd.DataFrame({s: obs(s).reindex(idx).SW_IN for s in sites})
    f["Swin"] = sw.where(sw.ge(0) & sw.le(1500)).mean(axis=1)
    f["clear"] = clear_sky(f.utc_hour, pd.Timestamp(day).dayofyear)
    # bounded transmissivity fill, gaps <= 3 h
    tau = (f.Swin/f.clear).where(f.clear > 20)
    tau = tau.interpolate(limit=3, limit_area="inside")
    f["Swin"] = f.Swin.where(f.Swin.notna(), (tau*f.clear).clip(0, 1500))
    f.loc[f.clear <= 0, "Swin"] = f.loc[f.clear <= 0, "Swin"].fillna(0.)
    for s in sites:
        o = obs(s).reindex(idx)
        f[f"H_{s}"]  = o.H.where(o.H_QC == 0)
        f[f"LE_{s}"] = o.LE.where(o.LE_QC == 0)
        f[f"TA_{s}"] = o.TA
        f[f"VPD_{s}"] = o.VPD
    return f.reset_index()

class Case(core.model):
    """CLASS with prescribed shortwave; optionally prescribed surface turbulent fluxes."""
    def __init__(self, x, frame, mode, site):
        self.frame, self.mode, self.site, self.elapsed = frame, mode, site, 0.
        self._h = frame.utc_hour.to_numpy()
        self._sw = frame.Swin.to_numpy()
        if mode == "prescribed":
            rho = 1.2
            self._wth = (frame[f"H_{site}"]/(rho*CP)).to_numpy()
            self._wq  = (frame[f"LE_{site}"]/(rho*LV)).to_numpy()
            ok = np.isfinite(self._wth) & np.isfinite(self._wq)
            self._h_f, self._wth, self._wq = self._h[ok], self._wth[ok], self._wq[ok]
        super().__init__(x)

    def _hour(self):
        return self.input.tstart + self.elapsed/3600.

    def run_radiation(self):
        super().run_radiation()
        hr = self._hour()
        self.Swin = float(np.interp(hr, self._h, self._sw))
        self.Swout = self.alpha*self.Swin
        self.Q = self.Swin-self.Swout+self.Lwin-self.Lwout

    def timestep(self):
        if self.mode == "prescribed":
            hr = self._hour()
            self.wtheta = float(np.interp(hr, self._h_f, self._wth))
            self.wq = float(np.interp(hr, self._h_f, self._wq))
        super().timestep()
        self.elapsed += self.dt

def build(day, site, prof, frame, mode, params=None, tstart=13.0, runtime=9*3600):
    """prof: dict from profiles.profile(). tstart in UTC hours (13 UTC = 07 LST)."""
    x = upstream_example()
    x.dt, x.tstart, x.runtime = 60., tstart, runtime
    x.sw_ml, x.sw_wind, x.sw_rad, x.sw_sl = True, True, False, False
    x.sw_ls = (mode == "coupled")
    for k in ("h","theta","dtheta","gammatheta","q","dq","gammaq","u","du","gammau","v","dv","gammav","Ps"):
        setattr(x, k, prof[k])
    x.sp = x.Ps
    o = obs(site)
    morn = o.loc[pd.Timestamp(day)+pd.Timedelta(hours=7)] if (pd.Timestamp(day)+pd.Timedelta(hours=7)) in o.index else None
    dd = o.loc[pd.Timestamp(day):pd.Timestamp(day)+pd.Timedelta(hours=8)]
    if morn is not None and np.isfinite(morn.SWC):
        x.wg = float(morn.SWC)/100.
    deep = dd[["SWC25","SWC50","SWC100"]].mean().mean()
    if np.isfinite(deep): x.w2 = float(deep)/100.
    ts = dd.TS.mean(); ts10 = dd.TS10.mean() if "TS10" in dd else ts
    if np.isfinite(ts):   x.Ts = float(ts)+273.15
    if np.isfinite(ts10): x.Tsoil = x.T2 = float(ts10)+273.15
    if params:
        for k, v in params.items(): setattr(x, k, v)
    x.wg = float(np.clip(x.wg, 0.02, x.wsat-0.01)); x.w2 = float(np.clip(x.w2, 0.02, x.wsat-0.01))
    return Case(x, frame, mode, site)

VARS = ("h","theta","q","H","LE","T2m","q2m","Ts","ustar","rs","ra","Swin","dtheta","dq")

def run(day, site, prof, frame, mode, params=None):
    import warnings, io, contextlib
    m = build(day, site, prof, frame, mode, params)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            m.run()
    o = m.out
    d = {"hour_utc": np.asarray(o.time, float)}
    for v in VARS:
        a = getattr(o, v, None)
        if a is not None: d[v] = np.asarray(a, float)
    return pd.DataFrame(d)
