"""Evaluate the physical launch phase and a complete set of phase shifts."""
from clocks import *
import sys
sys.path.insert(0,str(ROOT.parent/'relay'))
import model as kepler

def measure(q,channel='PDCSAP_FLUX',extra=None):
    f,noise=kepler.residual(q,channel,extra)
    a=np.full(len(q.t),np.nan)
    a[1:-1]=f[:-2]+f[1:-1]+f[2:]
    if np.isfinite(a).sum()<16:return a*np.nan,noise
    med=np.nanmedian(a)
    scale=1.4826*np.nanmedian(abs(a-med))
    if not np.isfinite(scale) or scale<=0:return a*np.nan,noise
    return np.clip((a-med)/scale,-5.,5.),noise

def nearest(t,v):
    # The boundaries are exactly halfway between adjacent Kepler cadences.
    return np.searchsorted((t[:-1]+t[1:])*.5,v)

def indices(q,r):
    # Consecutive opportunities at subintervals S / N represent all shifts.
    step=r.synodic/N
    first=int(np.ceil((q.t[0]-r.launch)/step))
    last=int(np.floor((q.t[-1]-r.launch-r.travel)/step))
    ids=np.arange(first,last+1,dtype='i8')
    launch=r.launch+step*ids
    return ids%N,nearest(q.t,launch),nearest(q.t,launch+r.travel)

def fold(q,r,z,pre=None):
    ph,ia,ib=indices(q,r) if pre is None else pre
    x,y=z[ia],z[ib]
    mask=np.isfinite(x)&np.isfinite(y)
    ph,x,y=ph[mask],x[mask],y[mask]
    count=np.bincount(ph,minlength=N)
    arrays=np.zeros((3,N))
    if not len(ph):return count,arrays,[]
    w=np.maximum(0.,np.minimum(x,y))
    for k,data in enumerate((w,x,y)):
        arrays[k]=np.bincount(ph,weights=data-data.mean(),minlength=N)
    a=ia[mask][ph==0]
    b=ib[mask][ph==0]
    events=[dict(quarter=q.number,departure_sample=q.t[i],arrival_sample=q.t[j],departure_z=u,
          arrival_z=v,paired=l,pair_baseline=w.mean(),sample1=i,sample2=j)
          for i,j,u,v,l in zip(a,b,x[ph==0],y[ph==0],w[ph==0])]
    return count,arrays,events

def evaluate(r,frames,cache=None):
    count=np.zeros(N,dtype=int)
    support=np.zeros(N,dtype=int)
    raw=np.zeros((3,N))
    records=[]
    for q,z in frames:
        c,g,e=fold(q,r,z,None if cache is None else cache[q.number])
        support+=c>0
        count+=c
        raw+=g
        records.extend(e)
    valid=(count>=8)&(support>=3)&(count>=.70*count[0])&(count<=1.30*count[0])
    score=raw/np.sqrt(np.maximum(count,1))
    w,x,y=score
    assert len(records)==count[0] and len(set(a['quarter'] for a in records))==support[0]
    good=bool(valid[0] and valid.sum()>=256)
    def upper(a):
        return np.mean(a[valid]>=a[0]-1.e-9) if good else np.nan
    strong=[a['quarter'] for a in records if a['departure_z']>1. and a['arrival_z']>1.]
    row=dict(kic=r.kic,src=r.src,dst=r.dst,origin=r.origin,destination=r.destination,
        travel=r.travel,synodic=r.synodic,launch=r.launch,trips=count[0],quarters=support[0],
        phases=valid.sum(),eligible=good,pair_score=w[0],launch_score=x[0],arrival_score=y[0],
        rank=upper(w),launch_rank=upper(x),arrival_rank=upper(y),strong_pairs=len(strong),strong_q=len(set(strong)))
    return row,records,np.where(valid,w,np.nan)
