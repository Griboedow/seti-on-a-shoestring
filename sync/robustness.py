"""Descriptive stress tests for clustered clocks and strong primary coincidences."""
import json
import numpy as np
import pandas as pd
from inference import ROOT,data,permute,summarize,DRAWS,SEED


def main():
    a=data('discovery')
    a=a[a.usable].reset_index(drop=True)
    most=a.grb_burst.value_counts().index[:2].tolist()
    report={'largest_clock_groups':{str(k):int((a.grb_burst==k).sum()) for k in most}}
    for label,q in [('without_two_largest',a[~a.grb_burst.isin(most)]),('strong_only',a[a.pos_score>=8])]:
        q=q.reset_index(drop=True)
        res,_=permute(q.pos_time.to_numpy(),q.tc.to_numpy(),q.sigma_d.to_numpy(),
                      q.groupby('sector').indices.values(),rng_seed=SEED+120)
        res['n']=len(q)
        report[label]=res
    # Keep both the number and times of strong pulses fixed in each sector.
    # This additional count diagnostic differs from the original Gaussian score.
    obs=0
    values=np.zeros(DRAWS)
    raw=a.pos_time.to_numpy()
    limit=a.tc.to_numpy()
    strong=a.pos_score.to_numpy()>=8
    width=2*a.sigma_d.to_numpy()
    rng=np.random.default_rng(SEED+121)
    for ids in a.groupby('sector').indices.values():
        hits=(abs(raw[ids][None,:]-limit[ids,None])<=width[ids,None])&strong[None,ids]
        obs+=int(np.trace(hits))
        j=np.arange(len(ids))
        for i in range(0,DRAWS,8192):
            end=min(i+8192,DRAWS)
            draw=rng.permuted(np.broadcast_to(j,(end-i,len(ids))),axis=1)
            values[i:end]+=hits[j,draw].sum(axis=1)
    report['post_hoc_strong_count']=summarize(obs,values)
    (ROOT/'robustness.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(report)


if __name__=='__main__':main()
