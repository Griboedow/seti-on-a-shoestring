"""Differential HARPS spectra and an exposure-integrated orbital matched filter."""
import numpy as np,pandas as pd,sys,json,hashlib,warnings
from scipy import ndimage as ndi
from pathlib import Path
from fetch import ROOT,SCR,path
sys.path.insert(0,str(ROOT.parent))
from reproducibility.frozen_inputs import locked_sha256
C=299792.458
STEP=1.0 # km/s grid
SCALE=256
N=int(np.ceil(np.log(6840/4960)*C/STEP/SCALE))*SCALE
WAVE=4960*np.exp(np.arange(N)*STEP/C)
SCAN=(WAVE>=5000)&(WAVE<=6800)
MASK=np.ones(N,bool)
for lo,hi in [(5295,5345),(5863,5965),(6260,6340),(6450,6615)]:
    MASK[(WAVE>=lo)&(WAVE<=hi)]=False
def label(name):return name.replace(' ','_')
def digest(p):
    # The archived HARPS tables used CRLF even when a checkout uses LF.
    return locked_sha256(p, csv_crlf=True)
def ingredients():
    return {f:digest(ROOT/f) for f in ('stack.py','test.py','orbits.csv','selection.csv')}
def data_for(planet,split):
    q=pd.read_csv(ROOT/'selection.csv')
    return q[(q.hostname==planet.hostname)&(q.split==split)].copy().reset_index(drop=True)
def load(q):
    m=[];allflux=[]
    for r in q.itertuples():
        p=path(r)
        meta=json.loads(p.with_suffix('.json').read_text())
        assert meta['dp_id']==r.dp_id and meta['specsys']=='BARYCENT' and meta['ucd']=='em.wl;obs.atmos'
        with np.load(p) as g:
            flux=np.interp(WAVE,g['wave'],g['flux'],left=np.nan,right=np.nan)
        allflux.append(flux.astype('f4'));m.append(meta)
    return pd.DataFrame(m),np.array(allflux)
def mad(y,axis):
    center=np.nanmedian(y,axis=axis,keepdims=True)
    return np.nanmedian(np.abs(y-center),axis=axis)*1.4826022185
def interpolate_blocks(vals):
    centers=np.arange(vals.shape[1])*SCALE+(SCALE-1)/2.
    smooth=[]
    for v in vals:
        ok=np.isfinite(v)&(v>0)
        if ok.sum()<len(v)*.5:raise ValueError('inadequate spectral coverage')
        smooth.append(np.interp(np.arange(N),centers[ok],v[ok]))
    return np.array(smooth,dtype='f4')
def block(y,fn):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        return interpolate_blocks(fn(y.reshape(len(y),-1,SCALE),axis=2))
def reduce_spectra(y):
    # Independent estimate per split. Reject the gap and strong telluric bands
    # before fitting the stationary template. Each spectrum is in atmospheric
    # wavelengths in the Solar System barycentric frame as delivered by ESO.
    good=np.isfinite(y)&(y!=0)&MASK
    cont=block(np.where(good,y,np.nan),np.nanmedian)
    f=np.where(good,y/cont,np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        template=np.nanmedian(f,axis=0)
        good&=(template>.20)&np.isfinite(template)
        res=f-template
        # A low-pass residual is a nuisance continuum variation. Clip it
        # before fitting to limit the response to single-pixel events.
        finite=np.where(good,np.clip(res,-.3,.3),0.)
        local=ndi.uniform_filter1d(finite,91,axis=1)
        support=ndi.uniform_filter1d(good.astype('f4'),91,axis=1)
        res=np.where(good,res-local/np.maximum(support,.1),np.nan)
        noise=block(res,mad)
        norm=res/noise
        extra=mad(norm,axis=0)
        usable=(extra<=3.5)&(np.isfinite(extra))
        good&=usable
        z=np.where(good,norm/np.maximum(extra,1.),0.)
    return np.clip(z,-7.,7.).astype('f4'),good,cont
def orbit(planet,meta):
    bjd=meta.bjd.to_numpy(dtype=float)
    if not np.all(np.isfinite(bjd)):raise ValueError('missing barycentric time')
    phase=((bjd-float(planet.pl_tranmid))/float(planet.pl_orbper))%1.
    dur=meta.exptime.to_numpy()/86400./float(planet.pl_orbper)
    vel=float(planet.kp)*np.sin(2*np.pi*phase)
    # Finite integration centered on pipeline BJD. Midpoint quadrature.
    u=(np.arange(41)+.5)/41.-.5
    vv=float(planet.kp)*np.sin(2*np.pi*(phase[:,None]+dur[:,None]*u))
    relative=(vv-vel[:,None])/STEP
    sigma=C/meta.resolution.to_numpy()/2.354820045/STEP
    assert np.isfinite(relative).all() and np.isfinite(sigma).all()
    return vel,relative,sigma
def kernel(displacements,sigma):
    n=int(np.ceil(max(abs(displacements))+4.5*sigma))
    grid=np.arange(-n,n+1)
    k=np.exp(-.5*((grid[:,None]-displacements[None,:])/sigma)**2).mean(axis=1)
    return k/np.linalg.norm(k)
def correlate(z,good,relative,sigma):
    out=[]
    for a,b,off,width in zip(z,good,relative,sigma):
        k=kernel(off,width)
        support=ndi.correlate1d(b.astype('f4'),k*k,mode='constant')
        r=ndi.correlate1d(a,k,mode='constant')/np.sqrt(np.maximum(support,.01))
        r[support<.90]=np.nan
        r=(r-np.nanmedian(r))/mad(r,axis=0)
        out.append(np.clip(r,-4.,4.).astype('f4'))
    return np.array(out)
def shift_rows(values,vel,idx=None):
    if idx is None:idx=np.arange(N)
    base=np.array(idx)[None,:]+np.asarray(vel)[:,None]/STEP
    j=np.floor(base).astype(np.int32)
    a=base-j
    j=np.clip(j,0,N-2)
    rows=np.arange(len(values))[:,None]
    return np.where((base>=0)&(base<N-1),(1.-a)*values[rows,j]+a*values[rows,j+1],np.nan).astype('f4')
def combine(r):
    n=np.isfinite(r).sum(axis=0)
    z=np.nansum(r,axis=0)/np.sqrt(np.maximum(n,1.))
    enough=n>=int(np.ceil(len(r)*.70))
    return np.where(enough,z,np.nan),n
def curve(z,vel):
    # Chunk intervals to avoid allocating several full float64 coordinate grids.
    out=[];counts=[]
    for j in range(0,N,8192):
        idx=np.arange(j,min(j+8192,N))
        s,n=combine(shift_rows(z,vel,idx))
        out.append(s);counts.append(n)
    v=np.concatenate(out)
    v[~SCAN]=np.nan
    return v,np.concatenate(counts)
def peaks(y,n=5):
    v=y.copy()
    x=[]
    for i in range(n):
        if not np.isfinite(v).any():break
        j=np.nanargmax(v)
        x.append(j)
        v[np.abs(np.arange(N)-j)*STEP<=50.]=np.nan
    return np.array(x,int)
def filtered(planet,q):
    meta,y=load(q)
    v,rel,sig=orbit(planet,meta)
    z,g,cont=reduce_spectra(y)
    return meta,correlate(z,g,rel,sig),v,rel,sig
def controls(f,vel,idx,seed=97822,draws=19999):
    # Keep widths and observing conditions attached to their own nights.
    # Permute the assigned midpoint velocities only.
    n=len(vel)
    rng=np.random.default_rng(seed)
    sel=np.argsort(rng.random((draws,n)),axis=1)
    guess=vel[None,:]/STEP+idx[:,None,None]
    j=np.floor(guess).astype(int);a=guess-j
    v=(1-a)*f[np.arange(n)[:,None],j]+a*f[np.arange(n)[:,None],j+1]
    obs=[]
    for k in range(len(idx)):
        r=v[k][np.arange(n)[None,:],sel]
        y,num=combine(r.T)
        obs.append(y)
    return np.array(obs)
def p_upper(v,x):
    ok=np.isfinite(v)
    if not np.isfinite(x) or ok.sum()==0:return 1.
    return (1.+np.sum(v[ok]>=x-1.e-6))/(1.+ok.sum())
def p_rate(v,x):
    ok=np.isfinite(v)
    if not np.isfinite(x) or ok.sum()==0:return 1.
    return np.sum(v[ok]>=x-1.e-6)/ok.sum()
def velocity_stats(planet,meta,v,relative):
    d=meta[['dp_id','host','proposal','bjd','berv','exptime','snr','resolution']].copy()
    d['planet']=planet.pl_name
    d['velocity_km_s']=v
    d['smear_km_s']=np.ptp(relative,axis=1)*STEP
    return d
