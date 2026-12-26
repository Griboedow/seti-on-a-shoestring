"""Recount all possible time pairs in quarters that yielded repeated images."""
import numpy as np
import pandas as pd

from acquire import ROOT
from pixels import read,DT
from diagnostics import raw_checks,common


def offsets(a,b,p):
    return abs(((a-b)/p+.5)%1.-.5)*p


def run():
    files = pd.read_csv(ROOT.parent/'nightside/inputs.csv')
    hosts = pd.read_csv(ROOT/'hosts.csv').set_index('kepid',drop=False)
    initial,more = [pd.read_csv(ROOT/f'{name}_events.csv') for name in ['checkpoint','second']]
    extra,pixel = [],[]
    for e in more[more.match==1].itertuples():
        r = files[(files.kepid==e.kepid)&(files.quarter==e.quarter)].iloc[0]
        record,px = raw_checks(hosts.loc[e.kepid],r,e)
        record.update(common(files,e))
        extra.append(record)
        pixel.extend(px)
    for name,rows in [('checks',extra),('pixels',pixel)]:
        pd.DataFrame(rows).to_csv(ROOT/f'second_{name}.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(extra).round(3).to_string(index=False))
    combined = pd.concat([initial,more])
    hits = combined[(combined.test=='outside')&(combined.match==1)]
    pairs = [(k,t) for k,t in hits.groupby('kepid') if len(t)>1]
    assert len(pairs)==2 and all(len(t)==2 for k,t in pairs)
    separation = {k:float(offsets(*t.time,hosts.loc[k].koi_period)) for k,t in pairs}
    # Re-evaluate the measured threshold from the unrounded TPF times below.
    samples,observed = {},{}
    for k,t in pairs:
        actual = []
        for e in t.itertuples():
            r = files[(files.kepid==k)&(files.quarter==e.quarter)].iloc[0]
            row,d = read(hosts.loc[k],r)
            idx = d['outside']
            flag = (d['quality'][idx]&128)!=0
            samples[k,e.quarter,True] = d['t'][idx[flag]]
            samples[k,e.quarter,False] = d['t'][idx]
            actual.append(d['t'][idx[d['cadence'][idx]==e.cadence]].item())
        observed[k] = offsets(*actual,hosts.loc[k].koi_period)
        assert abs(observed[k]-separation[k])<1e-8
    cut = min(observed.values())
    result = []
    for k,t in pairs:
        qa,qb = t.quarter
        for flagged in [True,False]:
            a,b = samples[k,qa,flagged],samples[k,qb,flagged]
            total = closer = window = 0
            for j in range(0,len(a),128):
                sub = a[j:j+128,None]
                dt = offsets(sub,b[None,:],hosts.loc[k].koi_period)
                valid = sub<b[None,:] if qa==qb else np.ones_like(dt,dtype=bool)
                total += valid.sum()
                closer += np.sum(valid&(dt<=cut+1e-10))
                window += np.sum(valid&(dt<=1.5*DT))
            assert total==(len(a)*(len(a)-1)//2 if qa==qb else len(a)*len(b))
            result.append(dict(kepid=k,q1=qa,q2=qb,flagged=int(flagged),
                observed_minutes=observed[k]*1440,threshold_minutes=cut*1440,
                n1=len(a),n2=len(b),pairs=total,close=closer,within=window,
                rate=closer/total,rate_window=window/total))
    x = pd.DataFrame(result)
    x.to_csv(ROOT/'pairs.csv',index=False,float_format='%.12g')
    print(x.to_string(index=False))
    print(1.-(1.-x[['rate','rate_window']]).groupby(x.flagged).prod())


if __name__=='__main__':
    run()
