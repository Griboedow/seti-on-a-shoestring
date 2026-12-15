"""Check the paired contrast once per target and once per spacecraft day."""
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def run():
    x=pd.read_csv(ROOT/'windows.csv')
    x['day']=np.floor(x.tdb)
    keys=['source_id','event']
    rows=[]
    for suffix in ('','_sky'):
        q=pd.read_csv(ROOT/f'differences{suffix}.csv')
        good=q[q.reason=='ok']
        pairs=x.copy()
        for on,name in [(True,'flare'),(False,'other')]:
            scores=good[good['shift'].eq(0)==on][keys+['low']].rename(columns={'low':name})
            pairs=pairs.merge(scores,on=keys,sort=False,validate='one_to_one')
        for held,d in pairs.groupby('held'):
            for key in ['source_id','day']:
                z=d.drop_duplicates(key)
                t=z.flare>=5
                c=z.other>=5
                a,b=(t&~c).sum(),(~t&c).sum()
                p=binomtest(a,a+b,alternative='greater').pvalue if a+b else 1.
                rows.append(dict(method='sky' if suffix else 'scale',held=held,key=key,pairs=len(z),
                       on_only=a,off_only=b,both=(t&c).sum(),p=p))
    g=pd.DataFrame(rows)
    print(g.to_string(index=False))
    g.to_csv(ROOT/'grouped.csv',index=False,lineterminator='\n')

if __name__=='__main__': run()
