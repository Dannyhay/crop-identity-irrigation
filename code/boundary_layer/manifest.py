"""Join morning profiles with flux-eligible days -> the CLASS4GL experiment manifest."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import pandas as pd, numpy as np, os, sys, datetime as dt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crop_table import croplab
W=WORK; S=["US-Ne1","US-Ne2","US-Ne3"]
LAT,LON,LONSTD=41.17,-96.45,-90.0

def solar(df):
    doy=df.time.dt.dayofyear.values; hr=df.time.dt.hour.values+0.5
    B=2*np.pi*(doy-81)/364.; eot=(9.87*np.sin(2*B)-7.53*np.cos(B)-1.5*np.sin(B))/60.
    ts=hr+(LON-LONSTD)/15.+eot
    w=np.radians(15*(ts-12)); dec=np.radians(23.45*np.sin(2*np.pi*(284+doy)/365.)); la=np.radians(LAT)
    cz=np.sin(la)*np.sin(dec)+np.cos(la)*np.cos(dec)*np.cos(w)
    return 1361*np.clip(cz,0,None)*(1+0.033*np.cos(2*np.pi*doy/365.))

def day_quality():
    out={}
    for s in S:
        v=pd.read_pickle(f"{W}/{s}.pkl").copy()
        v["date"]=v.time.dt.date; v["TOA"]=solar(v)
        day=v[(v.month.isin([6,7,8]))&(v.hour.between(8,16))]
        g=day.groupby("date")
        q=pd.DataFrame(dict(
            flux=g.apply(lambda x:int(((x.LE_F_MDS_QC==0)&(x.H_F_MDS_QC==0)).sum()),include_groups=False),
            rad =g.apply(lambda x:int((x.SW_IN_F.notna()&(x.TOA>50)).sum()),include_groups=False),
            kt  =g.apply(lambda x:(x.SW_IN_F[x.TOA>200]/x.TOA[x.TOA>200]).mean(),include_groups=False),
            ktsd=g.apply(lambda x:(x.SW_IN_F[x.TOA>200]/x.TOA[x.TOA>200]).std(),include_groups=False)))
        morn=v[(v.month.isin([6,7,8]))&(v.hour.between(5,8))].groupby("date").agg(
            swc_morn=("SWC_F_MDS_1","mean"), swc_n=("SWC_F_MDS_1","count"),
            swc2=("SWC_F_MDS_2","mean"), swc3=("SWC_F_MDS_3","mean"))
        out[s]=q.join(morn)
    return out

def build():
    P=pd.read_pickle(f"{W}/igra_profiles.pkl")
    ok3=P.groupby("date").ri_crit.nunique().eq(3)
    prof_days=set(ok3[ok3].index)
    Q=day_quality()
    idx=sorted(set(Q["US-Ne2"].index)&set(Q["US-Ne3"].index))
    rows=[]
    for dte in idx:
        a,b=Q["US-Ne2"].loc[dte],Q["US-Ne3"].loc[dte]
        c=Q["US-Ne1"].loc[dte] if dte in Q["US-Ne1"].index else None
        kt=np.nanmean([a.kt,b.kt]); ktsd=np.nanmean([a.ktsd,b.ktsd])
        pair=(a.flux>=6)&(b.flux>=6)&(a.rad>=7)&(b.rad>=7)&(a.swc_n>0)&(b.swc_n>0)
        clear=(kt>0.62)&(ktsd<0.14)
        y=dte.year
        c2,s2,o2=croplab("US-Ne2",y); c3,s3,o3=croplab("US-Ne3",y); c1,s1,o1=croplab("US-Ne1",y)
        rows.append(dict(date=dte,year=y,
            flux_ok=bool(pair), clear=bool(clear), sounding=dte in prof_days,
            eligible=bool(pair and clear and dte in prof_days),
            kt=kt, crop_Ne1=c1, crop_Ne2=c2, crop_Ne3=c3,
            crop_matched=(c2==c3), crop_src="documented" if s2=="documented" else "inferred",
            triple=bool(c is not None and c.flux>=6 and c.rad>=7 and c.swc_n>0),
            swc_Ne2=a.swc_morn, swc_Ne3=b.swc_morn,
            swc2_Ne2=a.swc2, swc2_Ne3=b.swc2, swc3_Ne2=a.swc3, swc3_Ne3=b.swc3))
    M=pd.DataFrame(rows)
    n3=M.groupby("year").swc_Ne3.mean(); z=(n3-n3.mean())/n3.std()
    M["drought_z"]=M.year.map(z)
    M["dry"]=M.drought_z<-1
    return M

if __name__=="__main__":
    M=build(); M.to_csv(f"{W}/class4gl_manifest.csv",index=False)
    P=os.environ.get("MEAD_ANALYSIS", WORK)
    M.to_csv(f"{P}/class4gl_manifest.csv",index=False)
    print("JJA days 2001-2024 with both towers present: %d"%len(M))
    print("  passing flux/soil screen ............ %d"%M.flux_ok.sum())
    print("  ... and near-clear-sky .............. %d"%(M.flux_ok&M.clear).sum())
    print("  ... and a morning sounding .......... %d   <-- EXPERIMENT SET"%M.eligible.sum())
    E=M[M.eligible]
    print("  ... of which crop-matched ........... %d"%E.crop_matched.sum())
    print("  ... and all three towers usable ..... %d"%(E.crop_matched&E.triple).sum())
    print("\n  crop-matched eligible days by configuration:")
    for (c,src),g in E[E.crop_matched].groupby(["crop_Ne2","crop_src"]):
        print("     %-6s %-11s %4d days over %2d years"%(c,src,len(g),g.year.nunique()))
    print("\n  drought stratification (rainfed-field SWC z < -1):")
    print("     dry-year eligible days: %d (years %s)"%(E.dry.sum(),sorted(E[E.dry].year.unique())))
    print("     of which crop-matched : %d"%(E.dry&E.crop_matched).sum())
    print("\n  eligible days per year:")
    t=E.groupby("year").size()
    print("     "+"  ".join("%d:%d"%(y,n) for y,n in t.items()))
