"""Is the evening bias a model error or a reference error?
Compare the same runs against (a) the 00Z sounding and (b) the towers' own 2 m measurements."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import sys,os,pickle,warnings,time,numpy as np,pandas as pd,datetime as dt
warnings.filterwarnings("ignore"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cases, profiles
W=WORK
recs=pickle.load(open(f"{W}/igra_soundings.pkl","rb"))
EV={}
for r in recs:
    if r["nominal"]!=0: continue
    p=profiles.profile(r,0.31,hmax=4000.)
    if p is None: continue
    EV[dt.date(r["year"],r["month"],r["day"])-dt.timedelta(days=1)]=p
P=pd.read_pickle(f"{W}/igra_profiles.pkl")
M=pd.read_csv(f"{W}/class4gl_manifest.csv",parse_dates=["date"])
E=M[(M.eligible)&(M.crop_matched)].copy(); E["d"]=E.date.dt.date
E=E[E.d.isin(EV)].sample(frac=1,random_state=1)
def q_from(TA,VPD,PA):            # TA degC, VPD hPa, PA kPa -> kg/kg
    es=6.112*np.exp(17.67*TA/(TA+243.5)); e=np.clip(es-VPD,0.01,None)
    return 0.622*e/(PA*10-0.378*e)
rows=[];t0=time.time()
for _,r in E.iterrows():
    if time.time()-t0>140: break
    d=r.d
    pr=P[(P.date==d)&(P.ri_crit==0.31)]
    if not len(pr): continue
    pr=pr.iloc[0].to_dict()
    try:
        fr=cases.day_frame(d,sites=("US-Ne2","US-Ne3"))
        o2=cases.run(d,"US-Ne2",pr,fr,"prescribed",params={"runtime":11*3600})
        o3=cases.run(d,"US-Ne3",pr,fr,"prescribed",params={"runtime":11*3600})
    except Exception: continue
    ev=EV[d]
    # tower observations at 18 LST
    th_tw=[];q_tw=[]
    for s in ("US-Ne2","US-Ne3"):
        ob=cases.obs(s); ts=pd.Timestamp(d)+pd.Timedelta(hours=18)
        if ts not in ob.index: continue
        row=ob.loc[ts]
        if not (np.isfinite(row.TA) and np.isfinite(row.VPD) and np.isfinite(row.PA)): continue
        th_tw.append((row.TA+273.15)*(100.0/row.PA)**(287.04/1004.7))   # potential temperature at 2 m
        q_tw.append(1000*q_from(row.TA,row.VPD,row.PA))
    if not th_tw: continue
    rows.append(dict(date=d,year=r.year,
        th_mod=np.mean([o.theta.iloc[-1] for o in (o2,o3)]),th_snd=ev["theta"],th_tw=np.mean(th_tw),
        q_mod=1000*np.mean([o.q.iloc[-1] for o in (o2,o3)]),q_snd=1000*ev["q"],q_tw=np.mean(q_tw)))
V=pd.DataFrame(rows).dropna(subset=["th_tw"])
V.to_csv(f"{W}/reference_test.csv",index=False)
def st(a,b,lab,u):
    m=np.isfinite(a)&np.isfinite(b); a,b=np.asarray(a)[m],np.asarray(b)[m]
    print("REF %-34s n=%3d  bias %+7.2f %-5s  RMSE %6.2f  r %.3f"%(lab,len(a),np.mean(a-b),u,np.sqrt(np.mean((a-b)**2)),np.corrcoef(a,b)[0,1]))
print("REF === same runs, two references, %d days ==="%len(V))
st(V.th_mod,V.th_snd,"MODEL theta vs 00Z sounding","K")
st(V.th_mod,V.th_tw,"MODEL theta vs TOWER 2 m theta","K")
st(V.th_snd,V.th_tw,"SOUNDING theta vs TOWER 2 m theta","K")
print("REF ---")
st(V.q_mod,V.q_snd,"MODEL q vs 00Z sounding","g/kg")
st(V.q_mod,V.q_tw,"MODEL q vs TOWER 2 m q","g/kg")
st(V.q_snd,V.q_tw,"SOUNDING q vs TOWER 2 m q","g/kg")
