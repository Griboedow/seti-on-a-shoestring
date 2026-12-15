"""Quantify when a signal confined to one endpoint can pass the paired test."""
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent

def flags(d,primary):
    d=d.copy()
    d['both_ranks']=d[primary]&(d.launch_rank<=.05/8)&(d.arrival_rank<=.05/8)
    d['separation_min']=abs(d.travel-d.synodic*np.rint(d.travel/d.synodic))*1440.
    # Cartesian overlap is checked on the actual measured trip windows below.
    return d

def analyse():
    x=flags(pd.read_csv(ROOT/'injections.csv'),'test_pass')
    by=['mode','amplitude','duty','jitter_min']
    s=x.groupby(by,sort=False,as_index=False).agg(n=('kic','size'),covered=('eligible','sum'),
          passing=('test_pass','sum'),both_ranks=('both_ranks','sum'))
    assert s.drop(columns='both_ranks').equals(pd.read_csv(ROOT/'recovery.csv'))
    s.to_csv(ROOT/'endpoint_tests.csv',index=False)
    if not (ROOT/'checked.csv').exists():return
    d=flags(pd.read_csv(ROOT/'checked.csv'),'passes')
    pairs=pd.read_csv(ROOT/'late_pairs.csv')
    rows=[]
    for r in d.itertuples():
        g=pairs[(pairs.kic==r.kic)&(pairs.channel==r.channel)]
        a={(q.quarter,int(q.sample1)+k) for q in g.itertuples() for k in [-1,0,1]}
        b={(q.quarter,int(q.sample2)+k) for q in g.itertuples() for k in [-1,0,1]}
        rows.append(dict(kic=r.kic,origin=r.origin,destination=r.destination,channel=r.channel,
            eligible=r.eligible,trips=r.trips,separation_min=r.separation_min,shared_samples=len(a&b),
            launch_rank=r.launch_rank,arrival_rank=r.arrival_rank,paired_rank=r.rank,primary_pass=r.passes,
            both_ranks=r.both_ranks))
    pd.DataFrame(rows).to_csv(ROOT/'endpoint_checks.csv',index=False)
if __name__=='__main__':analyse()
