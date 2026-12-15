"""Displaced Balmer wings. This script reads control spectra only."""
import json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtr
from astropy.io import fits

ROOT=Path(__file__).resolve().parent
W=np.arange(4100.,5101.)
CENTRES=np.array([4862.68,4341.68])
OFF=np.arange(-114.,115.,12.)
OFF=OFF[abs(OFF)>14.]
ANCHOR=(W>=4540)&(W<=4700)

def filters():
    poly=np.vander(OFF,3)
    q=np.linalg.qr(poly)[0]
    def profile(x):
        return np.exp(-.5*(x/15.)**2)
    d=CENTRES[:,None,None]**2*4.67e-7*np.linspace(3,7,41)[None,:,None]
    t=profile(OFF)-.5*(profile(OFF+d)+profile(OFF-d)).mean(axis=1)
    t=t-(t@q)@q.T
    t/=np.linalg.norm(t,axis=1)[:,None]
    assert np.abs(t@q).max()<1.e-12
    return t

def read(x):
    p=ROOT/'scratch'/x.file
    assert hashlib.sha256(p.read_bytes()).hexdigest()==x.sha256
    with fits.open(p,memmap=False) as ff:
        d=ff[1].data
        f=d['flux'].astype(float)
        if x.kind=='M':
            w=d['wavelength'].astype(float)
            ok=((d['DQ']&(~(16|1024|2048)))==0)&(d['error']>0)
            fwhm=5.46
        else:
            w=10.**d['loglam'].astype(float)
            ok=d['ivar']>0
            fwhm=2.7
        ok&=np.isfinite(w)&np.isfinite(f)
        w,f=w[ok],f[ok]
        assert w[0]<W[0] and w[-1]>W[-1] and np.all(np.diff(w)>0)
        gap=np.diff(w[(w>=4180)&(w<=5020)]).max()
        assert gap<12,(x.name,gap)
        z=gaussian_filter1d(np.interp(W,w,f),np.sqrt(12.**2-fwhm**2)/2.35482)
        return z/z[ANCHOR].mean()

def run():
    data=pd.read_csv(ROOT/'spectra.csv')
    primary=json.loads((ROOT/'anchor.json').read_text())['centre']
    t=filters()
    y=np.stack([read(x) for x in data.itertuples()])
    cut=np.stack([np.interp(CENTRES[:,None]+OFF,W,z) for z in y])
    raw=(cut*t).sum(axis=-1)
    s=np.column_stack([raw,raw.sum(axis=1)/np.sqrt(2.)])
    red=s[data.kind=='M']
    assert len(red)>=4 and (data.kind=='DAH').sum()>=5 and (data.kind=='DA').sum()>=15
    a,b=np.where(~np.eye(len(red),dtype=bool))
    rows=[]
    for i,x in data.query("kind=='DAH'").iterrows():
        comp=s[(data.kind=='DA')&(data.group==x.group)]
        assert len(comp)==3
        for frac in [0.,.30,primary,.55,1.]:
            diff=frac*(s[i]-comp[:,None,:])+(1.-frac)*(red[a]-red[b])
            for sn in [20,40,80,np.inf]:
                # Two independent measurements. Each filter has unit norm.
                p=ndtr(diff*(sn/np.sqrt(2))) if np.isfinite(sn) else (diff>0)+.5*(diff==0)
                v=p.mean(axis=(0,1))
                rows.append(dict(star=x['name'],MG=x.field,fraction=frac,snr=sn,
                                 beta=v[0],gamma=v[1],joint=v[2]))
    r=pd.DataFrame(rows)
    assert np.allclose(r.loc[r.fraction==0,['beta','gamma','joint']],.5)
    tab=r.groupby(['fraction','snr'])[['beta','gamma','joint']].mean()
    ok=bool((tab.loc[(primary,40)]>=[.75,.75,.80]).all())
    print(tab.round(4),'\n',r[(r.fraction==primary)&(r.snr==40)].round(3),'\nPass',ok)
    r.to_csv(ROOT/'by_star.csv',float_format='%.8g',index=False,lineterminator='\n')
    tab.to_csv(ROOT/'sensitivity.csv',float_format='%.8g',lineterminator='\n')

if __name__=='__main__':run()
