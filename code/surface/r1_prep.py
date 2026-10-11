"""R1 data preparation: hourly pickles (all columns used anywhere in the paper) and CLASS forcing inputs,
read directly from the AmeriFlux FLUXNET-1F v1.3_r1 hourly (FLUXMET_HR) members."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import pandas as pd, numpy as np, os
RAW = os.environ.get("MEAD_RAW", FLUXNET + "")
W   = os.environ.get("MEAD_WORK", WORK + "")
COLS = ["TIMESTAMP_START","TA_F","TA_F_QC","VPD_F","VPD_F_QC","PA_F","WS_F","WD","USTAR","RH",
        "SW_IN_F","SW_IN_F_QC","SW_OUT","LW_IN_F","LW_OUT","NETRAD","G_F_MDS","G_F_MDS_QC",
        "LE_F_MDS","LE_F_MDS_QC","LE_RANDUNC","LE_CORR","H_F_MDS","H_F_MDS_QC","H_RANDUNC","H_CORR",
        "SWC_F_MDS_1","SWC_F_MDS_2","SWC_F_MDS_3","SWC_F_MDS_4",
        "SWC_F_MDS_1_QC","SWC_F_MDS_2_QC","SWC_F_MDS_3_QC","SWC_F_MDS_4_QC",
        "TS_F_MDS_1","TS_F_MDS_2","P_F","P_ERA","TA_ERA","VPD_ERA","SW_IN_ERA","NIGHT",
        "NEE_VUT_REF","NEE_VUT_REF_QC","GPP_NT_VUT_REF","GPP_DT_VUT_REF","RECO_NT_VUT_REF"]
for s in ["US-Ne1","US-Ne2","US-Ne3"]:
    f = f"{RAW}/AMF_{s}_FLUXNET_FLUXMET_HR_2001-2024_v1.3_r1.csv"
    df = pd.read_csv(f, usecols=COLS, na_values=[-9999])
    ts = pd.to_datetime(df["TIMESTAMP_START"].astype(str), format="%Y%m%d%H%M")
    df.insert(0, "time", ts); df["year"] = ts.dt.year; df["month"] = ts.dt.month; df["hour"] = ts.dt.hour
    df.to_pickle(f"{W}/{s}.pkl")
    # CLASS forcing inputs (schema used by cases.py)
    REN = dict(TA_F="TA",VPD_F="VPD",PA_F="PA",WS_F="WS",SW_IN_F="SW_IN",LW_IN_F="LW_IN",
               TS_F_MDS_1="TS",TS_F_MDS_2="TS10",SWC_F_MDS_1="SWC",SWC_F_MDS_2="SWC25",SWC_F_MDS_3="SWC50",
               SWC_F_MDS_4="SWC100",LE_F_MDS="LE",H_F_MDS="H",LE_F_MDS_QC="LE_QC",H_F_MDS_QC="H_QC",
               NEE_VUT_REF="NEE",GPP_NT_VUT_REF="GPP")
    keep = ["time"] + list(REN) + ["USTAR","NETRAD","LE_RANDUNC","H_RANDUNC"]
    os.makedirs(f"{W}/inputs", exist_ok=True)
    df[keep].rename(columns=REN).to_csv(f"{W}/inputs/{s}_hourly.csv.gz", index=False, compression="gzip")
    nn = {c: int(df[c].notna().sum()) for c in ["NETRAD","G_F_MDS","LE_CORR","H_CORR","GPP_DT_VUT_REF","SWC_F_MDS_4","LE_RANDUNC"]}
    print(s, df.shape, ts.min(), ts.max(), nn)
