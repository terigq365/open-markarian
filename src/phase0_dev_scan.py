"""Development scan for the v3 group finder (development seeds 100-109 per scenario; NOT the final validation)."""
import sys; sys.path.insert(0,"src")
import numpy as np, pandas as pd
from joblib import Parallel, delayed
import phase0_simulate as S
from phase0_groups import find_groups_v3
plx_sample=np.load("data/derived/phase0_sim_plx_sample.npy")
def one(sc,seed):
    rng=np.random.default_rng(seed); df=S.make_field(*sc[1:],rng,plx_sample)
    kept=find_groups_v3(df.l.values,df.b.values,df.plx.values,df.plx_e.values,df["mul"].values,df["mub"].values,s_min=0)
    rows=[]
    for c in kept:
        m=c["members"]; pur=df.grp[m].mean(); comp=(df.grp&m).sum()/max(df.grp.sum(),1)
        rows.append(dict(sc=sc[0],seed=seed,true=bool(pur>=0.5 and comp>=0.5),S=c["S"],n=int(m.sum()),E=c["E"],pur=pur,comp=comp,sp=c["sig_pos"],sv=c["sig_v"],d=c["centre"][2]))
    return rows
DEV=list(range(100,110))  # development seeds (logged)
out=Parallel(n_jobs=10)(delayed(one)(s,k+1000*i) for i,s in enumerate(S.SCEN) for k in DEV)
r=pd.DataFrame([x for o in out for x in o]); r.to_csv("data/derived/phase0_method_dev_v3_candidates.csv",index=False)
pd.set_option("display.width",200)
cut=(r.sp<100)&(r.sv<4)
mx=r[cut&~r.true].groupby(["sc","seed"]).S.max()
print("max S of false groups per field (passing dispersion cuts): pct 50/90/95/100:", np.percentile(mx,[50,90,95,100]).round(1), "fields with any:",len(mx))
print(r[r.true].groupby("sc")[["S","n","pur","comp","sv","sp"]].median().round(2).to_string())
print(r[r.true].groupby("sc").S.min().round(1).to_string())
