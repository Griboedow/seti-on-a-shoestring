"""Freeze approach ranks, then test the departures without fitting any lag."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import sys,hashlib
import numpy as np
from scipy.ndimage import uniform_filter1d
from retrieve import ROOT,SCR,archive,verify,pd

GRID=np.arange(20.,151.,2.)
DISC=-GRID[::-1]
BANDS=['sap','pdc']

def load(r,k,early):
    sec=getattr(r,'sector'+k)
    p=archive.lcpath(r.tic,sec)
    if not p.exists():return None
    centre=getattr(r,'bjd'+k)
    scale=getattr(r,'scale'+k)
    with np.load(p,allow_pickle=False) as data:
        assert data['TICID']==r.tic and data['sector']==sec
        t=(data['time']-centre)*1440.
        ok=(data['flag']==0)&np.isfinite(t)
        if early:ok&=t < -10.
        flux=np.stack([data[a][ok] for a in BANDS])
        t=t[ok]
    keep=np.isfinite(flux).all(0)
    t=t[keep]
    assert np.all(np.diff(t)>0)
    return t,flux[:,keep],scale

def interp(data,grid,shift=0.):
    t,flux,scale=data
    x=scale*grid+np.asarray(shift)[...,None]
    if len(t)<2:return np.full((2,*x.shape),np.nan)
    j=np.clip(np.searchsorted(t,x),1,len(t)-1)
    dt=t[j]-t[j-1]
    w=np.where((dt<=2.5)&(x>=t[0])&(x<=t[-1]),(x-t[j-1])/dt,np.nan)
    return flux[:,j-1]*(1.-w)+flux[:,j]*w

def profile(x,mask):
    def moving(z):return uniform_filter1d(z,size=11,axis=-1,mode='constant')
    def avg(z):return np.sum(z,axis=-1,keepdims=True)/np.maximum(mask.sum(-1,keepdims=True),1)
    x=np.where(mask,x,0.)
    z=np.where(mask,x-moving(x)/np.maximum(moving(mask*1.),1./11.),0.)
    cap=4.*avg(abs(z))
    z=np.clip(z,-cap,cap)
    z=np.where(mask,z-avg(z),0.)
    norm=np.sqrt(np.sum(z*z,axis=-1,keepdims=True))
    return z/np.where(norm>0,norm,np.nan)

def compare(a,b):
    if b.ndim==3 and a.ndim==2:a=a[:,None,:]
    ok=np.isfinite(a[0])&np.isfinite(b[0])
    count=ok.sum(-1)
    coef=np.sum(profile(a,ok)*profile(b,ok),axis=-1)
    return count,np.where(count>=58,coef,np.nan)

def point(a,b,grid):
    if a is None or b is None:return dict(n=0,sap=np.nan,pdc=np.nan,score=np.nan)
    n,c=compare(interp(a,grid),interp(b,grid))
    return dict(n=int(n),sap=float(c[0]),pdc=float(c[1]),score=float(np.min(c)))

def offsets(tic,b):
    t=b[0]
    if len(t)<2:return np.empty(0)
    k=np.arange(np.ceil(t[0]/2.),np.floor(t[-1]/2.)+1.)
    k=k[abs(k)>180.]
    rng=np.random.default_rng([80417,int(tic)])
    return 2.*rng.choice(k,min(4095,len(k)),replace=False)

def rank_null(observed,null):
    n=int(np.isfinite(null).sum())
    beat=int((null>=observed).sum())
    p=min(1.,12.*(beat+1.)/(n+1.)) if np.isfinite(observed) and n>=1024 else np.nan
    return dict(usable=n,beat=beat if np.isfinite(observed) else None,adjusted=p)

def displaced(a,b,shifts,grid=GRID):
    first=interp(a,grid)
    v=[]
    for j in range(0,len(shifts),512):
        v.append(compare(first,interp(b,grid,shifts[j:j+512]))[1].min(0))
    return np.concatenate(v) if v else np.empty(0)

def save(table,name):
    table.to_csv(ROOT/name,index=False,lineterminator='\n',float_format='%.15g')

def run(late=False):
    verify(late)
    records=[]
    d=pd.read_csv(ROOT/('predictions.csv' if late else 'targets.csv'))
    for i,r in enumerate(d.itertuples(),1):
        a,b=[load(r,k,not late) for k in '12']
        z=point(a,b,GRID if late else DISC)
        if late:
            ref=displaced(a,b,offsets(r.tic,b)) if np.isfinite(z['score']) else np.empty(0)
            z.update(rank_null(z['score'],ref))
            z.update(approach=r.score,passed=bool(r.score>=.45 and z['score']>=.45 and z['adjusted']<=.05))
        records.append(dict(tic=r.tic,**z))
        if i%100==0:print(i,flush=True)
    scores=pd.DataFrame(records)
    verify(late)
    if late:
        save(scores,'tests.csv')
        print(scores.to_string(index=False))
    else:
        rank=scores.sort_values(['score','tic'],ascending=[False,True])
        save(rank,'ranking.csv')
        pred=rank.dropna().head(12).merge(d,on='tic',validate='one_to_one')
        save(pred,'predictions.csv')
        print(len(rank.dropna()),len(pred),pred.score.tolist())
        verify(late=True,create=True)

if __name__=='__main__':run('--late' in sys.argv)
