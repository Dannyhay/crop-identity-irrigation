"""Bulk-Richardson mixed-layer extraction from IGRA soundings -> CLASS initial state."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np
G=9.81; RD=287.04; CP=1004.7; P0=1e5; EPS=0.622

def _es(T):  # T in C -> Pa
    return 611.2*np.exp(17.67*T/(T+243.5))

def thermo(p,T,rh,dpdp):
    th=(T+273.15)*(P0/p)**(RD/CP)
    e=np.where(np.isfinite(rh), rh/100.*_es(T), np.nan)
    bad=~np.isfinite(e)
    if bad.any():
        Td=T-dpdp
        e=np.where(bad, _es(Td), e)
    q=EPS*e/(p-(1-EPS)*e)
    thv=th*(1+0.61*q)
    return th,q,thv

def profile(rec, ri_crit=0.31, zmax_fit=3000., hmax=1500.):
    p,z,T,rh,dpdp,wd,ws = (rec[k] for k in ("p","z","T","rh","dpdp","wd","ws"))
    m=np.isfinite(p)&np.isfinite(z)&np.isfinite(T)
    p,z,T,rh,dpdp,wd,ws=[a[m] for a in (p,z,T,rh,dpdp,wd,ws)]
    o=np.argsort(z); p,z,T,rh,dpdp,wd,ws=[a[o] for a in (p,z,T,rh,dpdp,wd,ws)]
    keep=np.concatenate([[True],np.diff(z)>0.5])            # drop duplicate heights
    p,z,T,rh,dpdp,wd,ws=[a[keep] for a in (p,z,T,rh,dpdp,wd,ws)]
    if len(z)<8: return None
    th,q,thv=thermo(p,T,rh,dpdp)
    u=np.where(np.isfinite(ws)&np.isfinite(wd),-ws*np.sin(np.radians(wd)),0.)
    v=np.where(np.isfinite(ws)&np.isfinite(wd),-ws*np.cos(np.radians(wd)),0.)
    # surface reference: mean of the lowest 50 m, robust to a single noisy level
    zs=z[0]; near=(z-zs)<=50.
    if near.sum()<1: near=np.arange(len(z))<1
    thvs=np.nanmean(thv[near]); us=np.nanmean(u[near]); vs=np.nanmean(v[near])
    du2=(u-us)**2+(v-vs)**2
    with np.errstate(divide="ignore",invalid="ignore"):
        Rib=(G/thvs)*(thv-thvs)*(z-zs)/np.where(du2>0.1,du2,0.1)
    # first upward crossing of the threshold above 50 m
    above=(z-zs)>50.
    idx=np.where(above&(Rib>=ri_crit))[0]
    if not len(idx): return None
    k=int(idx[0])
    if k>0 and np.isfinite(Rib[k-1]) and Rib[k-1]<ri_crit and Rib[k]>Rib[k-1]:
        f=(ri_crit-Rib[k-1])/(Rib[k]-Rib[k-1])
        h=z[k-1]+f*(z[k]-z[k-1])-zs
    else:
        h=z[k]-zs
    h=float(h)
    if not (50.<=h<=hmax): return None
    ml=(z-zs)<=h
    if ml.sum()<2: ml=np.arange(len(z))<2
    th_ml=np.nanmean(th[ml]); q_ml=np.nanmean(q[ml])
    u_ml=np.nanmean(u[ml]); v_ml=np.nanmean(v[ml])
    ft=((z-zs)>h)&((z-zs)<=h+zmax_fit)
    if ft.sum()<3: return None
    def lapse(y):
        yy=y[ft]; zz=(z-zs)[ft]; g=np.isfinite(yy)
        if g.sum()<3: return np.nan,np.nan
        sl,ic=np.polyfit(zz[g],yy[g],1)
        return sl, ic+sl*h            # slope, value extrapolated to h+
    gth,th_top=lapse(th); gq,q_top=lapse(q)
    if not (np.isfinite(gth) and gth>0 and th_top-th_ml>0): return None
    gu,u_top=lapse(u);   gv,v_top=lapse(v)
    return dict(h=float(h), theta=float(th_ml), dtheta=float(th_top-th_ml), gammatheta=float(gth),
                q=float(q_ml), dq=float(q_top-q_ml), gammaq=float(gq),
                u=float(u_ml), du=float(u_top-u_ml), gammau=float(gu),
                v=float(v_ml), dv=float(v_top-v_ml), gammav=float(gv),
                Ps=float(p[0]), z_sfc=float(zs), nlev=int(len(z)), ri_crit=ri_crit)
