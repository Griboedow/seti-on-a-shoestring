"""Measure rising versus falling positions in a single flux-matched pair per flare."""
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import binom

from measure import N,TARGET,Visit,targets

# Unit = 20 s read, with a slow midpoint falling between two reads.
K=np.arange(-18,54)
MIN=(K+.5)/3
PEAK=np.flatnonzero((MIN>-2)&(MIN<8))


def residual(v,start,degree=1,corrected=True):
    a,b=np.searchsorted(v.t,[start-1/24,start+1/24])
    dt=(v.t[a:b]-start)*1440
    base=(dt<-5)|(dt>30)
    keep=(dt>-6)&(dt<18)
    if base.sum()<90 or not keep.any():
        return None
    data=v.data[a:b]
    p=data[:,2:4]-v.center-corrected*data[:,4:6]
    y=np.column_stack((data[:,0],p*data[:,:1]))
    design=np.polynomial.polynomial.polyvander(dt,degree)
    coef=np.linalg.lstsq(design[base],y[base],rcond=None)[0]
    expected=design[keep]@coef
    extra=(y[keep]-expected)/expected[:,:1]
    extra[:,1:]-=extra[:,:1]*(coef[0,1:]/coef[0,0])
    out=np.full((len(K),3),np.nan)
    ids=np.rint(dt[keep]*3-.5).astype(int)-K[0]
    assert len(np.unique(ids))==len(ids) and np.max(abs(dt[keep]-MIN[ids]))<.025
    out[ids]=extra
    return out


def matches(y):
    f=np.where(np.isfinite(y),y,-np.inf)
    peak=PEAK[np.argmax(f[:,PEAK],axis=1)]
    i=np.arange(len(f))
    top=f[i,peak]
    valid=(f>.015)&(f>.25*top[:,None])&(f<.85*top[:,None])
    pre=peak[:,None]+np.arange(-12,0)
    post=peak[:,None]+np.arange(1,31)
    log=np.log(np.maximum(f,.001))
    error=abs(log[i[:,None],pre][:,:,None]-log[i[:,None],post][:,None,:])
    error[~(valid[i[:,None],pre][:,:,None]&valid[i[:,None],post][:,None,:])]=np.inf
    a,b=np.divmod(error.reshape(len(f),-1).argmin(axis=1),post.shape[1])
    return peak,pre[i,a],post[i,b],error[i,a,b]


def differences(segments,a,b,axis):
    i=np.arange(len(segments))
    def loc(t):
        values=segments[i,t]
        with np.errstate(divide="ignore",invalid="ignore"):
            return values[:,1:]/values[:,:1]
    delta=loc(a)-loc(b)
    return delta@axis,delta@np.array([-axis[1],axis[0]])


def measure(v,axis,events,case):
    rows=[]
    for start in events:
        seg=residual(v,start,1+(case=="quadratic"),case!="raw")
        if seg is None:
            continue
        peak,rise,fall,err=matches(seg[None,:,0])
        if err[0]>.05:
            continue
        shift,perp=differences(seg[None,:,:],rise,fall,axis)
        p,a,b=peak[0],rise[0],fall[0]
        rows.append(dict(name=TARGET[v.row.archive_tic],sector=v.row.sector,case=case,
                         start=start,peak=seg[p,0],rise=seg[a,0],fall=seg[b,0],
                         t_peak=MIN[p],t_rise=MIN[a],t_fall=MIN[b],log_gap=err[0],
                         shift=shift[0],perp=perp[0]))
    return rows


def trials(v,axis,times,rng):
    # Match the phase within a 120 s bin. Use complete 24-minute quiet snippets.
    times=np.asarray(times)
    quiet=[]
    for t in rng.permutation(v.t[::12]+10/86400):
        if min(abs(t-times))<40/1440:
            continue
        q=residual(v,t)
        if q is not None and np.isfinite(q).all() and np.max(abs(q[:,0]))<.025:
            quiet.append(q)
            if len(quiet)>=256:
                break
    print(v.row.sector,"quiet",len(quiet),flush=True)
    assert len(quiet)>=20
    quiet=np.stack(quiet)
    out=[]
    for t in times:
        seg=residual(v,t)
        if seg is None or not np.isfinite(seg[PEAK,0]).any():
            continue
        profile=np.maximum(0,seg[:,0])
        peak=PEAK[np.nanargmax(profile[PEAK])]
        sims=quiet[rng.integers(len(quiet),size=N)].copy()
        sims[:,:,0]+=profile
        sims[:,:,1:]+=.25*profile[None,:,None]*axis
        _,a,b,err=matches(sims[:,:,0])
        one=differences(sims,a,b,axis)[0]
        sims[:,peak+1:,1:]-=.05*profile[None,peak+1:,None]*axis
        two=differences(sims,a,b,axis)[0]
        out.append(np.where(err[:,None]<=.05,np.stack((one,two),1),np.nan))
    return np.stack(out,axis=1)


def summarize(table,label):
    pos=int((table["shift"]>0).sum())
    n=len(table)
    block=table.groupby("sector")["shift"]
    votes=block.apply(lambda x:np.sign(x).sum())
    reverse=np.array(list(product([-1,1],repeat=len(votes))))
    exact=np.mean((reverse@votes.values)>=votes.sum())
    counts=table.groupby("name")["shift"]
    return dict(case=label,n=n,positive=pos,median=table["shift"].median(),p=binom.sf(pos-1,n,.5),
                perp_median=table.perp.median(),perp_positive=(table.perp>0).sum(),
                visits=len(votes),positive_visits=(block.median()>0).sum(),
                positive_stars=((counts.median()>0)&(counts.size()>=3)).sum(),block_p=exact)


def sensitivity(shifts,ids,stars,label):
    count=np.isfinite(shifts).sum(axis=1)
    votes=(shifts>0).sum(axis=1)
    passed=(binom.sf(votes-1,count,.5)<=.01)&(votes>count/2)
    positive=np.zeros(len(votes))
    total=np.zeros(len(votes))
    for group in np.unique(ids):
        x=shifts[:,ids==group]
        n=np.isfinite(x).sum(axis=1)
        total+=n>0
        positive[n>0]+=np.nanmedian(x[n>0],axis=1)>0
    supported=np.zeros(len(votes))
    for star in np.unique(stars):
        x=shifts[:,stars==star]
        n=np.isfinite(x).sum(axis=1)
        supported[n>=3]+=np.nanmedian(x[n>=3],axis=1)>0
    hit=passed&(positive>total/2)&(supported>=2)
    return dict(injected=label,trials=len(votes),n_median=np.median(count),sign_pass=passed.sum(),
                full_pass=hit.sum(),positive_fraction=votes.sum()/count.sum(),
                median=np.nanmedian(np.nanmedian(shifts,axis=1)))


if __name__=="__main__":
    rng=np.random.default_rng(128513)
    vis=pd.read_csv("visits.csv").query('case=="main" and scale_ratio>=1.01')
    src=pd.read_csv("events.csv").query('cadence=="slow"')
    rows,sim,ids,names=[],[],[],[]
    for _,fast,slow in targets():
        if slow.sector not in vis.sector.values:
            continue
        v=Visit(fast)
        axis=vis[vis.sector==slow.sector][["axis_col","axis_row"]].values[0]
        times=src[src.sector==slow.sector].start.values
        for tag in ("main","raw","quadratic"):
            rows.extend(measure(v,axis,times,tag))
        noise=trials(v,axis,times,rng)
        sim.append(noise)
        ids.extend([slow.sector]*noise.shape[1])
        names.extend([slow.archive_tic]*noise.shape[1])
    data=pd.DataFrame(rows)
    data.to_csv("pairs.csv",index=False,float_format="%.13g")
    main=data[data.case=="main"]
    summary=[summarize(group,case) for case,group in data.groupby("case",sort=False)]
    summary.extend([summarize(main[main.peak<.30],"low"),summarize(main[main.log_gap<=.03],"close")])
    summary.extend(summarize(g,n) for n,g in main.groupby("name"))
    result=pd.DataFrame(summary)
    print(result.to_string(index=False))
    result.to_csv("pair_stats.csv",index=False,float_format="%.9g")
    arr=np.concatenate(sim,axis=1)
    power=pd.DataFrame([sensitivity(arr[:,:,k],np.array(ids),np.array(names),w) for k,w in enumerate((0,.05))])
    print(power.to_string(index=False))
    power.to_csv("pair_power.csv",index=False,float_format="%.9g")
