"""Empirical recovery of weak, shared, two-level 11-transit words in the catalog.
Keeps original observation times, quality cuts and backgrounds. This cannot measure
sensitivity to signals removed by the upstream survey or fitting pipeline.
"""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[var]="1"
import numpy as np
import pandas as pd
import search as s

NTRIAL=120
L=11
RAMPS=(0.,.25,.5,1.,2.)
def run():
    rng=np.random.default_rng(s.SEED)
    raw,meta,_=s.load()
    sets=s.prepare(raw,meta)
    baseline=[s.make_profiles(raw,sets,i) for i in [0,1]]
    keys,valid=sets[L]
    obs_pairs=np.column_stack(np.where(np.triu(valid,1)))
    rows=[]
    for trial,(i,j) in enumerate(obs_pairs[rng.choice(len(obs_pairs),size=NTRIAL,replace=False)]):
        ka,kb=keys[i],keys[j]
        code=rng.permutation(np.array([1.]*5+[-1.]*6))
        code=(code-code.mean())/code.std()
        shift=int(rng.integers(L))
        if trial%20==0:print("Trial",trial,flush=True)
        for amplitude in RAMPS:
            train,test=({l:a.copy() for l,a in p.items()} for p in baseline)
            for k,lag in [(ka,0),(kb,shift)]:
                _,t0,y0,_,_=raw[k][0]
                sig=s.detrend(t0,y0)[1]
                for stage,mat in enumerate((train,test)):
                    n,t,y,_,_=raw[k][stage]
                    z=s.detrend(t,y+amplitude*sig*code[(n+lag)%L])[0]
                    for length,(names,_) in sets.items():
                        if k in names:
                            mat[length][names.index(k)]=s.profile(n,z,length)
            found=s.discover(train,sets,meta)
            rank=next((x for x,c in enumerate(found) if c[1]==L and c[2]==i and c[3]==j and c[4]==shift),None)
            p=1.0 if rank is None else s.validate(train,test,found)[rank]["p_phase_family"]
            rows.append(dict(trial=trial,KOI_A=ka,KOI_B=kb,shift=shift,amp_rms=amplitude,
                             recovered=rank is not None,confirmed=p<.05,p_phase_family=p))
    out=pd.DataFrame(rows)
    out.to_csv("injections.csv",index=False,float_format="%.8g")
    summ=out.groupby("amp_rms").agg(trials=("trial","size"),in_top10=("recovered","sum"),also_p_below_005=("confirmed","sum"))
    print(summ)
    summ.to_csv("recovery.csv")

if __name__=="__main__":run()
