"""Diagnostic LCL from mixed-layer state (Bolton 1980 + hypsometric)."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import numpy as np
RD,CP,P0,G = 287.04,1004.7,1e5,9.81
def lcl_height(theta,q,Ps):
    theta=np.asarray(theta,float); q=np.clip(np.asarray(q,float),1e-6,0.05); Ps=float(Ps)
    T=theta*(Ps/P0)**(RD/CP)                      # surface-level temperature, K
    e=q*Ps/(0.622+0.378*q)                        # vapour pressure, Pa
    lg=np.log(np.clip(e,1.,None)/611.2)
    Td=243.5*lg/(17.67-lg)+273.15                 # dewpoint, K
    Td=np.minimum(Td,T-1e-3)
    Tl=1.0/(1.0/(Td-56.0)+np.log(T/Td)/800.0)+56.0   # Bolton LCL temperature
    pl=Ps*(Tl/T)**(CP/RD)
    Tbar=0.5*(T+Tl)
    return (RD*Tbar/G)*np.log(Ps/pl)              # metres above the surface
