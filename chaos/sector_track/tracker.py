"""Forecast the orientation of sector products using past angles and fixed exposure."""
import numpy as np

TAU=2*np.pi


def running(x,left,right):
    """Sum indices in [t-left,t-right) with zero exposure before the first tick."""
    c=np.cumsum(x,axis=-1)
    c=np.concatenate((np.zeros_like(c[...,:1]),c),axis=-1)
    t=np.arange(x.shape[-1]+1)
    return c[...,np.maximum(0,t-right)]-c[...,np.maximum(0,t-left)]


def effective(w):
    return float(w.sum()**2/(w@w)) if w.any() else 0.


def previous(w):
    pair=np.minimum(w[1:],w[:-1])
    j=np.arange(len(pair))
    meta=[]
    for left,right in ((41,21),(21,1),(41,1)):
        total=running(pair,left,right)
        den=running(pair**2,left,right)
        eff=np.where(den>1e-12,total**2/np.maximum(1e-12,den),0.)
        centroid=running(pair*j,left,right)/np.maximum(total,1e-12)
        meta.append((eff,centroid))
    good=meta[2][0]>=12-1e-9
    fit=good&(meta[0][0]>=4-1e-9)&(meta[1][0]>=4-1e-9)
    return dict(good=good,fit=fit,early=meta[0][1],recent=meta[1][1],pairs=pair)


def support(w,cut):
    past=previous(w)
    valid=past["good"]
    n=len(w)
    for start,end in ((0,cut),(cut,n)):
        v=w[start:end]
        pred=valid[start:end]
        a=v*pred
        b=np.minimum(v[:-1],v[1:])*pred[:-1]
        c=np.minimum.reduce([v[:-2],v[1:-1],v[2:]])*pred[:-2]
        d=b*pred[1:]
        values=[a,b,c,d]
        eff=[effective(z) for z in values]
        totals=[int((z>0).sum()) for z in values]
        info=dict(effective=eff, counts=totals, eligible=min(eff)>=32-1e-9,
                  affine=int((past["fit"][start:end]&(v>0)).sum()))
        yield slice(start,end),values,info


def forecast(d,w,cut):
    past=previous(w)
    a=d*past["pairs"]
    constant=np.angle(running(a,41,1))
    first=running(a,41,21)
    last=running(a,21,1)
    good=past["fit"]
    b=np.angle(last*first.conj())/np.where(good,past["recent"]-past["early"],1.)
    b=np.where(good,b,0.)
    affine=np.where(good,np.angle(last)+b*(np.arange(len(w))-past["recent"]),constant)
    frozen=np.angle(a[...,:cut-1].sum(axis=-1,keepdims=True))
    return dict(constant=(constant,0.),affine=(affine,b),
                frozen=(np.broadcast_to(frozen,constant.shape),0.))


def avg(q,w):
    return (q*w).sum(axis=-1)/(w.sum() or 1.)


def counts(labels,w,m):
    bins=labels+m*np.arange(len(labels))[:,None]
    return np.bincount(bins.ravel(),weights=np.broadcast_to(w,bins.shape).ravel(),
                       minlength=m*len(labels)).reshape(-1,m)/(w.sum() or 1.)


def changes(y,m,axis):
    ref=np.angle(np.exp(1j*axis))
    labels=np.floor((m*y-ref)/TAU).astype(int)
    return (np.diff(labels,axis=-1)+np.rint(np.diff(ref,axis=-1)/TAU).astype(int))%m


def score(y,w,cut,m,truth=None):
    if y.ndim==2:
        y=y[None]
    z=np.exp(1j*m*y)
    d=z[...,:-1]**2*z[...,1:].conj()
    e=z[...,:-2]**4*z[...,2:].conj()
    estimates=forecast(d,w,cut)
    rows={}
    regions=list(support(w,cut))
    for model,(a,b) in estimates.items():
        axis=a+b
        u=z*np.exp(-1j*axis)
        one=d*np.exp(-1j*a[...,:-1])
        two=e*np.exp(-1j*(3*a+b)[...,:-2])
        step=changes(y,m,axis)
        status={}
        for j,(ix,wt,meta) in enumerate(regions):
            pair=slice(ix.start,max(ix.start,ix.stop-1))
            triple=slice(ix.start,max(ix.start,ix.stop-2))
            p=avg(one[...,pair],wt[1]).real.min(axis=1)
            q=avg(two[...,triple],wt[2]).real.min(axis=1)
            spread=np.maximum.reduce([abs(avg(u[...,ix]**order,wt[0])).max(axis=1)
                                      for order in (1,2,4)])
            allowed=max(.25,2.3/np.sqrt(meta["effective"][0] or 1))
            status.update({f"one_{j}":p,f"two_{j}":q,f"width_{j}":spread})
            status[("early","late")[j]]=(p>=.35)&(q>=.18)&(spread<=allowed)&meta["eligible"]
        # The last region is the later interval.
        r=step[...,pair]
        x,h=r[:,0],r[:,1]
        g,l=counts(x,wt[3],m),counts(h,wt[3],m)
        agree=avg(x==h,wt[3])
        expected=(g*l).sum(axis=1)
        largest=np.maximum(g.max(axis=1),l.max(axis=1))
        ok=(agree>=.70-1e-12)&(agree-expected>=.15-1e-12)&(largest<=.75+1e-12)
        status.update(agreement=agree,expected=expected,largest=largest,labels=ok)
        status["passed"]=status["early"]&status["late"]&ok
        if truth is not None:
            accurate=(r==(np.diff(truth,axis=-1)%m)[...,pair]).all(axis=1)
            status["correct"]=avg(accurate,wt[3])
            status["scheduled"]=(accurate&(wt[3]>0)).sum(axis=1)/max(1,len(wt[3]))
        rows[model]=status
    return rows
