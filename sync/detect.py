"""Frozen timing-blind pulse detector, comparably applied to positive/negative data."""
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view
from archive import ROOT,load

SERIES=('pdc','sap','background','cx','cy')
MIN_N=7200


def valid(d,start,end):
    ok=(d['flag']==0)&(d['time']>=start)&(d['time']<=end)
    for k in SERIES:ok&=np.isfinite(d[k])
    for k in ('epdc','esap'):ok&=np.isfinite(d[k])&(d[k]>0)
    return ok


def floors(d,ok):
    consecutive=ok[1:]&ok[:-1]&(np.diff(d['cad'])==1)
    out={}
    for k in SERIES:
        dx=np.diff(d[k])[consecutive]
        s=1.4826*np.median(np.abs(dx-np.median(dx)))/np.sqrt(2.)
        if 'e'+k in d:s=max(s,np.median(d['e'+k][ok]))
        out[k]=max(s,1e-14)
    return out


def series_stats(x,m,noise):
    # Windows are [8 baseline, 1 guard, m pulse, 1 guard, 8 baseline].
    w=sliding_window_view(x,18+m)
    a,b=w[:,:8],w[:,-8:]
    left=a.mean(axis=1)
    right=b.mean(axis=1)
    pooled=np.sqrt(.5*(a.var(axis=1,ddof=1)+b.var(axis=1,ddof=1)))
    s=np.maximum(noise,pooled)
    pulse=w[:,9:9+m]
    mid=pulse.mean(axis=1)
    diagnostic=np.abs(mid-.5*(left+right))/(s*np.sqrt(1./m+1./16))
    return left,right,s,pulse,mid,diagnostic


def flux_score(stats,sign,m):
    left,right,s,pulse,mid,_=stats
    base=np.maximum(sign*left,sign*right)
    height=sign*mid-base
    edge1=sign*pulse[:,0]
    edge2=sign*pulse[:,-1]
    accept=(height>0)&(np.minimum(edge1,edge2)>base+.15*height)
    accept&=(np.abs(edge1-edge2)<=np.maximum(.65*height,3*s))
    runner_up=np.partition(sign*pulse,-2,axis=1)[:,-2]
    strength=np.minimum(height/np.sqrt(1./m+1./8),np.sqrt(m)*(runner_up-base))/s
    return np.where(accept,strength,0.),height


def search(d,ok,noise,signs=(1,-1)):
    """Return all accepted pulses. The predicted response times are never inputs."""
    entries={s:[] for s in signs}
    for m in (3,5):
        h=9+m//2
        whole=sliding_window_view(ok,18+m).all(axis=1)
        whole&=(d['cad'][2*h:]-d['cad'][:-2*h]==2*h)
        diagnostics=np.column_stack([series_stats(d[k],m,noise[k])[-1] for k in SERIES[2:]])
        good=whole&(diagnostics.max(axis=1)<=5.)
        pdc=series_stats(d['pdc'],m,noise['pdc'])
        sap=series_stats(d['sap'],m,noise['sap'])
        for sign in signs:
            a,ap=flux_score(pdc,sign,m)
            b,ab=flux_score(sap,sign,m)
            quality=np.minimum(a,b)
            ids=np.flatnonzero(good&(quality>0))
            if not len(ids):continue
            entries[sign].append(np.column_stack((ids+h,np.full(len(ids),m),quality[ids],
                           a[ids],b[ids],ap[ids],ab[ids],diagnostics[ids])))
    out={}
    for sign,groups in entries.items():
        if not groups:
            out[sign]=np.empty((0,10));continue
        x=np.concatenate(groups)
        idx=np.lexsort((x[:,1],x[:,0],-x[:,2]))
        out[sign]=x[idx]
    return out


def strongest(d,x,prefix):
    names=('score','pdc_score','sap_score','pdc_height','sap_height','bg_z','cx_z','cy_z')
    info={'n_pulses':len(x),'time':np.nan,'cadence':np.nan,'m':np.nan,**{k:0. for k in names},
          'other_8':0,'other_half_strength':0}
    if len(x):
        j,m=x[0,:2].astype(int)
        info.update(time=d['time'][j],cadence=d['cad'][j],m=m,**dict(zip(names,x[0,2:])))
        # Count separated peaks, ignoring overlapping widths of the same pulse.
        blocks=[]
        for index,_,score,*_ in x:
            if score<min(8.,x[0,2]/2):break
            if abs(index-j)<=10 or any(abs(index-b)<=10 for b in blocks):continue
            blocks.append(index)
            info['other_8']+=int(score>=8.)
            info['other_half_strength']+=int(score>=x[0,2]/2)
    return {prefix+k:v for k,v in info.items()}


def evaluate(row):
    rec=dict(TICID=row.TICID,sector=row.sector,usable=False,reason=row.status)
    if row.status!='ok':return rec
    if not row.crowd>=.8:
        rec['reason']='crowding'
        return rec
    d=load(row.TICID,row.sector)
    ok=valid(d,row.start,row.end)
    rec['n_good']=int(ok.sum())
    if ok.sum()<MIN_N:
        rec['reason']='coverage'
        return rec
    noise=floors(d,ok)
    rec.update(usable=True,reason='used',pdc_noise=noise['pdc'],sap_noise=noise['sap'],
               pdc_med=np.median(d['pdc'][ok]),sap_med=np.median(d['sap'][ok]))
    hits=search(d,ok,noise)
    rec.update(strongest(d,hits[1],'pos_'))
    rec.update(strongest(d,hits[-1],'neg_'))
    return rec


def analyze(stage):
    assert stage in ('discovery','holdout')
    q=pd.read_csv(ROOT/'forecast.csv')
    q=q[q.role==stage].copy()
    a=pd.read_csv(ROOT/f'manifest_{stage}.csv')
    assert len(a)==len(q)
    tab=q.merge(a[['TICID','sector','crowd','status']],on=['TICID','sector'],validate='one_to_one')
    assert len(tab)==len(q)
    records=[]
    for i,row in enumerate(tab.itertuples(),1):
        records.append(evaluate(row))
        if i%100==0:print(stage,i,flush=True)
    data=pd.DataFrame(records)
    data.to_csv(ROOT/f'peaks_{stage}.csv',index=False,float_format='%.14g')
    print(data.reason.value_counts())
    print(data[['pos_score','neg_score']].quantile([.1,.5,.9,.95,.99,1]))


if __name__=='__main__':
    import sys
    analyze(sys.argv[1])
