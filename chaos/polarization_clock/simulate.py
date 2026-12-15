"""Conditional polarization-switching replays on measured burst envelopes."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
from scipy.ndimage import gaussian_filter1d
from voltage import HERE,FILES,records,table,centres
from reduction import STEP,LENGTH,integrate
from receiver import evaluate,WIDTHS,intensity
from study import locked

ARMS=('gaussian','arcsine','chaos','brighter','leakage','asynchronous','dispersion',
      'steady','unpolarized','modes','timer','smooth','exchange')
REPS=80
RM=93586.
TRUTH=('gaussian','arcsine','chaos','brighter','leakage','dispersion')

@lru_cache(None)
def envelope(key):
    row=next(r for r in records('profiles.csv') if r['pulse']==key)
    freq=centres(key)[0].reshape(4,14)[[int(row['first']),int(row['second'])]]
    with np.load(HERE/f'{key}.npz') as f:
        I=f['on'][...,0]
    target=I.sum(axis=(1,2),keepdims=True)
    time=np.maximum(0,gaussian_filter1d(I.mean(axis=1,keepdims=True),1.5,axis=2))
    freq_w=np.maximum(0,I.mean(axis=2,keepdims=True))
    E=time*freq_w
    E*=target/E.sum(axis=(1,2),keepdims=True)/np.sqrt(STEP/2)
    return np.repeat(np.sqrt(E),STEP,axis=2),freq

def scene(key,i,arm):
    rng=np.random.default_rng([32461,i,list(FILES).index(key)])
    w=WIDTHS[i%4]
    origin=int(rng.integers(w))
    cells=(np.arange(LENGTH)-origin)//w+1
    seq=rng.integers(0,2,size=(2,cells.max()+1))[:,cells]
    if arm!='asynchronous':
        seq[1]=seq[0]
    if arm=='dispersion':
        seq[1,2:]=seq[0,:-2]
    if arm=='timer':
        seq[:]=np.array([0,1,1,0,1,0,0,1])[cells%8]
    if arm in ('steady','unpolarized'):
        seq[:]=0
    theta0=rng.uniform(0,np.pi)
    # A geometric, unclocked dwell process with the same mean dwell as fair bits.
    switches=rng.uniform(size=LENGTH)<1/(2*w)
    if arm=='modes':
        seq[:]=np.cumsum(switches)%2
    amp,freq=envelope(key)
    phase=theta0+RM*(299.792458/freq)**2
    psi=phase[:,:,None]+np.pi/2*seq[:,None,:]
    if arm=='smooth':
        psi=phase[:,:,None]+.75*np.cos(np.pi*(np.arange(LENGTH)-origin)/w)
    psi=np.repeat(psi,STEP,axis=-1)
    xy=np.exp(2j*np.pi*freq[:,:,None]*.0025)
    def normal():
        return (rng.normal(size=amp.shape)+1j*rng.normal(size=amp.shape))/np.sqrt(2)
    n0,n1,carrier,other=[normal() for _ in range(4)]
    if arm in ('arcsine','chaos'):
        q=np.cos(2*np.pi*rng.random((2,*amp.shape)))
        if arm=='chaos':
            # Independent 128-step starts bound finite precision collapse.
            view=q.reshape(*q.shape[:-1],-1,128)
            for k in range(1,128):
                view[...,k]=2*view[...,k-1]**2-1
        carrier=q[0]+1j*q[1]
    s=amp*carrier*(np.sqrt(2) if arm=='brighter' else 1)
    if arm=='exchange':
        # The source is stationary. A receiver change acts before secondary additive noise.
        u,v=s*np.cos(phase[:,:,None]),s*np.sin(phase[:,:,None])
        swap=np.repeat(seq[:,None,:],STEP,axis=2)>0
        x,y=np.where(swap,-v,u),np.where(swap,u,v)
    elif arm=='unpolarized':
        x,y=s/np.sqrt(2),amp*other/np.sqrt(2)
    else:
        x,y=s*np.cos(psi),s*np.sin(psi)
    if arm=='leakage':
        x,y=x+.15j*y,.9*y+.1*x
    v=np.stack([x+n0,y*xy+n1],axis=-1)
    return integrate(v.reshape(28,-1,2)).reshape(2,14,LENGTH,4),2*seq[0]-1

def trial(job):
    i,arm=job
    width=None
    audit=[]
    errors=bits=0
    for j,key in enumerate(FILES):
        on,truth=scene(key,i,arm)
        za,zb=intensity(on)
        row,_,signs=evaluate(on,dict(pulse=key,z_A=za,z_B=zb),width,962340+100*i+j)
        width=row['width']
        audit.append(row)
        if j>0 and row['passes'] and arm in TRUTH:
            idx=np.r_[0,np.flatnonzero(np.arange(LENGTH)%width==row['offset'])]
            idx=np.unique(np.r_[idx,LENGTH])
            mid=(idx[1:]+idx[:-1])//2
            mid=mid[np.diff(idx)==width]
            err=int(np.sum(signs[mid]!=truth[mid]))
            errors+=min(err,len(mid)-err)
            bits+=len(mid)
    passed=audit[0]['passes'] and sum(r['passes'] for r in audit[1:])>=2
    recovered=passed and arm in TRUTH and width==WIDTHS[i%4]
    return dict(arm=arm,trial=i,scale=WIDTHS[i%4],selected=width,
                **{r['pulse']:int(r['passes']) for r in audit},joint=int(passed),
                recovered=int(recovered),errors=errors if recovered else 0,bits=bits if recovered else 0)

def summary(rows):
    out=[]
    for arm in ARMS:
        for w in (0,*WIDTHS):
            sub=[r for r in rows if r['arm']==arm and (not w or int(r['scale'])==w)]
            out.append(dict(arm=arm,width=w,trials=len(sub),
                            **{k:sum(int(r[k]) for r in sub) for k in [*FILES,'joint','recovered','errors','bits']}))
    return out

if __name__=='__main__':
    locked()
    jobs=[(i,arm) for i in range(REPS) for arm in ARMS]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(trial,jobs,chunksize=8))
    table('trials.csv',rows)
    agg=summary(rows)
    table('sensitivity.csv',agg)
    for r in agg:
        if not r['width']:
            print(r)
