"""Independent validation: modelled late-afternoon mixed layer vs the observed 00Z sounding."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import sys, os, pickle, warnings, numpy as np, pandas as pd, datetime as dt
warnings.filterwarnings("ignore"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cases, profiles
from lcl import lcl_height
W=WORK
recs=pickle.load(open(f"{W}/igra_soundings.pkl","rb"))
EV={}
for r in recs:
    if r["nominal"]!=0: continue
    p=profiles.profile(r,0.31)
    if p is None: continue
    # 00Z belongs to the afternoon of the PREVIOUS local day (UTC-6)
    d=dt.date(r["year"],r["month"],r["day"])-dt.timedelta(days=1)
    EV[d]=dict(h=p["h"],theta=p["theta"],q=p["q"],reltime=r["reltime"])
print("VAL evening profiles available: %d days"%len(EV))
M=pd.read_csv(f"{W}/class4gl_manifest.csv",parse_dates=["date"])
P=pd.read_pickle(f"{W}/igra_profiles.pkl")
E=M[(M.eligible)&(M.crop_matched)].sort_values("date")
rows=[]
import time; t0=time.time()
for _,r in E.iterrows():
    if time.time()-t0>140: break
    d=r.date.date()
    if d not in EV: continue
    pr=P[(P.date==d)&(P.ri_crit==0.31)]
    if not len(pr): continue
    pr=pr.iloc[0].to_dict(); fr=cases.day_frame(d,sites=("US-Ne1","US-Ne2","US-Ne3"))
    o={}
    for s in ("US-Ne2","US-Ne3"):
        try: o[s]=cases.run(d,s,pr,fr,"prescribed",params={"runtime":11*3600})
        except Exception: pass
    if len(o)<2: continue
    ev=EV[d]
    # the field-area-weighted mean of the two surfaces is the best proxy for the
    # regional surface the sounding actually sampled
    hm=np.mean([o[s].h.iloc[-1] for s in o]); tm=np.mean([o[s].theta.iloc[-1] for s in o])
    qm=np.mean([o[s].q.iloc[-1] for s in o])
    rows.append(dict(date=d,year=r.year,crop=r.crop_Ne2,dry=bool(r.dry),
        h_mod=hm,h_obs=ev["h"],theta_mod=tm,theta_obs=ev["theta"],
        q_mod=1000*qm,q_obs=1000*ev["q"],
        h_Ne2=o["US-Ne2"].h.iloc[-1],h_Ne3=o["US-Ne3"].h.iloc[-1],reltime=ev["reltime"]))
V=pd.DataFrame(rows); V.to_csv(f"{W}/validation_evening.csv",index=False)
def stats(a,b,lab,unit):
    m=np.isfinite(a)&np.isfinite(b); a,b=np.asarray(a)[m],np.asarray(b)[m]
    bias=np.mean(a-b); rmse=np.sqrt(np.mean((a-b)**2)); r=np.corrcoef(a,b)[0,1]
    print("VAL %-22s n=%3d  bias %+8.2f %-6s  RMSE %7.2f  r %.3f  obs mean %8.2f"%(lab,len(a),bias,unit,rmse,r,b.mean()))
print("VAL === modelled 18 LST vs observed 00Z sounding (%d days, %d years) ==="%(len(V),V.year.nunique()))
stats(V.theta_mod,V.theta_obs,"mixed-layer theta","K")
stats(V.q_mod,V.q_obs,"mixed-layer q","g/kg")
stats(V.h_mod,V.h_obs,"mixed-layer depth h","m")
print("VAL --- by crop ---")
for c,g in V.groupby("crop"):
    print("VAL  %-6s n=%3d  theta bias %+5.2f K  q bias %+5.2f g/kg  h bias %+6.0f m"
          %(c,len(g),(g.theta_mod-g.theta_obs).mean(),(g.q_mod-g.q_obs).mean(),(g.h_mod-g.h_obs).mean()))
