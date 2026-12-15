"""Orbit-frame glints and a first-four-harmonic nuisance model on a folded grid."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
CAT=pd.read_csv(ROOT/'planets.csv')
MASK=pd.read_csv(ROOT/'mask.csv')
N=2048
PHI=(np.arange(N)+.5)/N
ANGLES=np.arange(360)/360.
B=np.column_stack([np.ones(N)]+[f(2*np.pi*k*PHI) for k in range(1,5) for f in (np.sin,np.cos)])
COLS=['pdc','sap','background','cx','cy']
NROT=99999

def wrap(phi):
    return (phi+.5)%1-.5

def clear(p):
    return .8*p.pl_trandur/24+1./720.

class Geometry:
    def __init__(self,p):
        self.p=p
        self.period=p.pl_orbper
        self.t0=p.pl_tranmid-2457000.
        self.sini=np.sin(np.deg2rad(p.incl))
        self.radius=1./p.aR
        self.half=np.arcsin(np.sin(np.arcsin(self.radius)/2.)/self.sini)/np.pi
        self.duration=2*self.half*self.period
        self.ok=abs((ANGLES+.25)%.5-.25)>(self.half+clear(p)/self.period)
        self.index=np.flatnonzero(self.ok)
        self.centers=ANGLES[self.ok]
        self.h=csr_matrix(self.light(self.centers[:,None],PHI[None,:]))
        self.h2=self.h.multiply(self.h).tocsr()
        self.visible=(self.h>0).astype(float).tocsr()
        self.expected=np.ravel(self.visible.sum(axis=1))/N

    def light(self,c,phase):
        # The reflection is an isometry. The angular distance between the
        # outgoing directions at centre and time t also measures the displacement
        # of the incident ray from the stellar centre.
        delta=2*np.pi*(phase-c)
        cosangle=1.-self.sini**2*(1.-np.cos(delta))
        distance2=(1.-cosangle*cosangle)/self.radius**2
        mu=np.sqrt(np.clip(1.-distance2,0.,1.))
        relative=(cosangle-self.sini*np.cos(2*np.pi*phase))/(1.-self.sini*np.cos(2*np.pi*c))
        return np.where((cosangle>0)&(distance2<=1.)&(relative>0),
                    relative*(1.-.30*(1.-mu)-.22*(1.-mu)**2),0.)

    def phase(self,t):return ((t-self.t0)/self.period)%1.

    def predict(self,t,j):
        return self.light(ANGLES[j],self.phase(t))

    def solve(self,n,y):
        # y consists of per-bin sums, n the number of unmasked measurements.
        # Weighted partial regression on counts avoids treating empty bins as data.
        design=n[:,None]*B
        normal=B.T@design
        coeff=self.h@design
        hinv=np.linalg.solve(normal,coeff.T).T
        den=(self.h2@n)-np.sum(coeff*hinv,axis=1)
        num=self.h@y-hinv@(B.T@y)
        support=np.rint(self.visible@n).astype(int)
        good=(den>1.e-6)&(support>=12)&(support>=.5*n.sum()*self.expected)
        if good.sum()<60:good[:]=False
        result=np.full((360,y.shape[1]),np.nan)
        result[self.index[good]]=num[good]/den[good,None]
        return result,support,den

def raw(tic,sector):
    with np.load(SCR/f'lc_{int(tic)}_{int(sector)}.npz') as f:
        assert int(f['TICID'])==tic and int(f['sector'])==sector
        t=f['time'];ok=np.isfinite(t)&(f['flag']==0)&np.isfinite(f['pdc'])&np.isfinite(f['sap'])
        for m in MASK[MASK.tic==tic].itertuples():
            phase=(t-(m.pl_tranmid-2457000.))/m.pl_orbper
            ok&=abs((phase+.25)%.5-.25)*m.pl_orbper>clear(m)
        data={c:f[c] for c in COLS}
        return t,f['cad'],ok,data,float(f['crowd'])

def trend(y,cad,ok,width):
    # A regular cadence grid protects the time span across long gaps.
    index=(cad-cad[0]).astype(int)
    a=np.full(index[-1]+1,np.nan)
    a[index[ok]]=y[ok]
    half=int(np.ceil(width*360.))
    base=pd.Series(a).rolling(2*half+1,center=True,min_periods=max(12,half//5)).median().to_numpy()[index]
    out=y-base
    out[~ok]=np.nan
    if np.isfinite(out).sum()<100:return out*np.nan
    scale=1.4826*np.nanmedian(abs(out-np.nanmedian(out)))
    if not scale>0:return out*np.nan
    return np.clip(out,-6.*scale,6.*scale)

def evaluate(g,time,fields=('pdc',),pulse=None):
    t,cad,ok,d,crowd=time
    vals=[]
    for field in fields:
        y=d[field].astype(float)
        keep=ok&np.isfinite(y)
        if keep.sum()<100:return np.full((360,len(fields)),np.nan),0
        if field in ('pdc','sap'):
            y=(y/np.median(y[keep])-1)*1.e6
            if pulse is not None:
                j,amount=pulse
                y+=g.predict(t,j)*amount*(1. if field=='pdc' else crowd)
        vals.append(trend(y,cad,keep,max(1.,5.*g.duration)))
    vals=np.stack(vals,axis=1)
    keep=np.all(np.isfinite(vals),axis=1)
    if keep.sum()<100 or not len(g.index):return np.full((360,len(fields)),np.nan),0
    k=np.minimum(N-1,np.floor(g.phase(t[keep])*N).astype(int))
    n=np.bincount(k,minlength=N)
    y=np.column_stack([np.bincount(k,weights=x,minlength=N) for x in vals[keep].T])
    if (n>0).sum()<100 or np.linalg.cond(B.T@(n[:,None]*B))>1.e9:
        return np.full((360,len(fields)),np.nan),0
    return g.solve(n,y)[0],keep.sum()

def scale_rows(a):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        med=np.nanmedian(a,axis=1,keepdims=True)
        s=1.4826*np.nanmedian(abs(a-med),axis=1,keepdims=True)
        z=np.clip(a/np.where(s>0,s,np.nan),-4,4)
        counts=np.isfinite(z).sum(axis=0)
        scores=np.nansum(z,axis=0)/np.sqrt(np.maximum(counts,1))
        positive=(z>0).sum(axis=0)
        median=np.nanmedian(a,axis=0)
    return z,counts,scores,positive,median

def test_rank(z,j,tic):
    rng=np.random.default_rng(261136679+int(tic))
    keep=z[np.isfinite(z[:,j])]
    if len(keep)<3:return np.nan
    trials=np.zeros(NROT)
    for row in keep:trials+=rng.choice(row[np.isfinite(row)],NROT)
    return (1+np.sum(trials>=keep[:,j].sum()-1.e-10))/(NROT+1)
