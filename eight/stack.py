"""Move each 18-second spectrum into a chosen frame before combining visits."""
from pathlib import Path
import numpy as np,pandas as pd,sys,json,hashlib
from scipy.special import ndtr
from scipy.ndimage import uniform_filter1d,correlate1d
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
sys.path.insert(0,str(ROOT.parent))
from velocities.model import frequency_ratio
from reproducibility.frozen_inputs import locked_sha256
FRAMES=('system','star','b','c')
CENTER=1420495000.
STEP=1.4
GRID=CENTER+STEP*np.arange(-71428,71429)
def table():
    q=pd.read_csv(ROOT/'archive.csv').merge(pd.read_csv(ROOT/'headers.csv'),validate='one_to_one')
    assert len(q)==48 and (q.nt==16).all() and (q.foff<0).all()
    return q.sort_values(['session','part']).reset_index(drop=True)
def trajectory(q):
    t=q.tstart.values[:,None,None]+q.tsamp.values[:,None,None]*(np.arange(16)[None,:,None]+np.array([0.,.5,1.])[None,None,:])/86400
    tracks={body:frequency_ratio(t,body) for body in FRAMES}
    tracks['receiver']=np.ones_like(t)
    return t,tracks
def describe():
    q=table()
    t,models=trajectory(q)
    records=[]
    for body,ratio in models.items():
        a=ratio[:,0,0];b=ratio[:,-1,-1]
        assert a.shape==(48,)
        for i,r in q.iterrows():
            records.append(dict(key=r.key,frame=body,mjd=r.tstart,
              lower_MHz=GRID.min()*ratio[i].min()/1e6,upper_MHz=GRID.max()*ratio[i].max()/1e6,
              central_Hz=CENTER*(a[i]+b[i])*.5,rate_Hz_s=(b[i]-a[i])*CENTER/(16*r.tsamp),
              smear_Hz=np.mean(abs(ratio[i,:,2]-ratio[i,:,0]))*CENTER,
              curvature_Hz=np.max(abs(ratio[i,:,1]-.5*(ratio[i,:,0]+ratio[i,:,2])))*CENTER))
    v=pd.DataFrame(records)
    assert v.lower_MHz.min()>1419.452 and v.upper_MHz.max()<1421.248
    print(v.groupby('frame').agg({'lower_MHz':'min','upper_MHz':'max','rate_Hz_s':['min','max'],
        'smear_Hz':'max','curvature_Hz':'max'}).round(5).to_string())
    v.to_csv(ROOT/'coverage.csv',index=False,float_format='%.12g')
    np.savez(SCR/'paths.npz',mjd=t,**models)
def robust(x):
    m=np.median(x);s=1.4826*np.median(abs(x-m))
    assert np.isfinite(s) and s>0
    return (x-m)/s
def normalize(power):
    # Local median and median absolute deviation in 512-channel blocks.
    n=len(power);k=n//512
    a=power[:k*512].reshape(k,512)
    c=np.median(a,axis=1)
    s=1.4826*np.median(abs(a-c[:,None]),axis=1)
    ok=np.isfinite(c)&np.isfinite(s)&(s>0)
    assert ok.mean()>.98
    grid=255.5+np.arange(k)*512
    x=np.arange(n)
    scale=np.interp(x,grid[ok],s[ok])
    z=(power-np.interp(x,grid[ok],c[ok]))/scale
    z=np.clip(np.nan_to_num(z,nan=0.),-4.,6.)
    # Suppress broad Galactic emission and residual gain structure.
    z-=uniform_filter1d(z,1001,mode='nearest')
    return z.astype('f4'),scale
def line(x,width,sigma=.8):
    # Unit integrated area in one native channel. Uniform exposure sweep.
    w=np.maximum(width,1.e-6)
    return (ndtr((x+w/2)/sigma)-ndtr((x-w/2)/sigma))/w
def kernel(width):
    k=int(np.ceil(width/2+5.))
    h=line(np.arange(-k,k+1,dtype=float),width)
    return h/np.linalg.norm(h)
def row_score(z,first,channel,ratios,grid=GRID):
    width=abs(ratios[2]-ratios[0])*CENTER/channel
    h=kernel(width)
    # The midpoint of the two ends estimates the time-averaged frequency
    # to better than one channel. Use the actual central frequency.
    ix=(grid*ratios[1]-first)/channel
    start=int(np.floor(ix.min()))-len(h)-2
    stop=int(np.ceil(ix.max()))+len(h)+2
    assert start>=0 and stop<len(z)
    f=correlate1d(z[start:stop],h,mode='constant')
    return np.interp(ix-start,np.arange(len(f)),f).astype('f4')
def file_hash(p):return locked_sha256(p)
def inputs():
    return {s:file_hash(ROOT/s) for s in ['archive.csv','headers.csv','stack.py','protocol.md','experiment.py',
        '../velocities/fit.json','../velocities/model.py','../velocities/core.py','../velocities/astrometry.csv','coverage.csv']}
def scan(r,models):
    with np.load(SCR/(r.key+'.npz')) as a:
        f=1e6*a['frequency_MHz'];x=a['power']
    step=(f[-1]-f[0])/(len(f)-1)
    assert abs(step+r.foff*1.e6)<1.e-7 and x.shape==(16,len(f))
    assert np.isfinite(x).all()
    out={k:np.zeros(len(GRID),dtype='f8') for k in models}
    for i,y in enumerate(x):
        z,_=normalize(y)
        for k,rates in models.items():
            out[k]+=row_score(z,f[0],step,rates[i])
    return np.stack([robust(out[k]) for k in models]).astype('f4')
if __name__=='__main__':describe()
