"""Keep only individually usable Kepler orbits for the energy test."""
import hashlib
import sys
import numpy as np
import pandas as pd
from astropy.io import fits

from physics import ROOT,bound,eclipse

sys.path.insert(0,str(ROOT.parent/'dropped'))
from acquire import path,fetch,sample,SCRATCH
from pixels import DT

MODELS = ['exact','day','lag','shift']


def metadata(restore=False):
    files = pd.read_csv(ROOT/'inputs.csv')
    files = files[files.status=='ok']
    if restore:
        sample()
    raw = pd.read_csv(SCRATCH/'koi.csv.gz',comment='#')
    hosts = pd.read_csv(ROOT.parent/'dropped/hosts.csv').merge(
        raw[['kepoi_name','koi_smass','koi_srad']],on='kepoi_name',validate='one_to_one')
    hosts = hosts[hosts.koi_period<=10]
    catalog = []
    for r in hosts.itertuples():
        selected = files[(files.kepid==r.kepid)&(files.quarter<=5)]
        temperatures = []
        for f in selected.itertuples():
            if restore:
                assert fetch(f.kepid,f.quarter).get('sha256')==f.sha256
            file = path(f.kepid,f.quarter)
            assert hashlib.sha256(file.read_bytes()).hexdigest()==f.sha256
            value = fits.getheader(file,0).get('TEFF')
            if value and value>300.:
                temperatures.append(value)
        if not temperatures:
            continue
        limits = bound(r,np.median(temperatures))
        if limits is not None:
            catalog.append(dict(**r._asdict(),**limits))
    return files,pd.DataFrame(catalog).drop(columns=['Index']),raw


def estimate(x,y,r,noise=None):
    dt,duration = DT/r.koi_period,r.koi_duration/(24.*r.koi_period)
    if len(x)*dt<.60 or np.min(x)>-.35 or np.max(x)<.35:
        return None
    fraction = eclipse(x,r.k,r.koi_impact,duration,dt)
    if np.max(fraction)<.8:
        return None
    angle = 2*np.pi*x
    v = 1-fraction
    day = .5*(1+np.cos(angle))*v
    night = v-day
    mat = np.column_stack((np.ones_like(x),x,np.sin(angle),np.cos(2*angle),np.sin(2*angle),day,night))
    if np.linalg.matrix_rank(mat)<7:
        return None
    W = np.linalg.pinv(mat)
    penalty = np.linalg.norm(W[-1])
    if penalty>5.:
        return None
    base = W @ y
    shifted = 1-eclipse(x-.5*duration,r.k,r.koi_impact,duration,dt)
    profiles = np.column_stack((night+.5*day,day,(.75-.25*np.cos(angle-np.pi/6))*v,
                                (.75-.25*np.cos(angle))*shifted))
    # Direct refit check for each of the four unit responses at 2,000 ppm.
    check = np.linalg.lstsq(mat,y[:,None]+2000*profiles,rcond=None)[0]
    response = W @ profiles
    np.testing.assert_allclose(check[-2:],base[-2:,None]+2000*response[-2:],atol=1.e-6,rtol=1.e-9)
    row = dict(n=len(x),max_hidden=fraction.max(),penalty=penalty,
               day=base[-2],night=base[-1],residual=np.sqrt(np.mean((y-mat@base)**2)))
    for i,name in enumerate(MODELS):
        row['d_'+name],row['n_'+name] = response[-2:,i]
    if noise is not None:
        distinct = fraction*(1.-np.cos(angle))*.5
        upper = np.sin(np.pi*(duration+dt)/2)**2
        assert distinct.max()<=upper+1e-10
        residual = distinct-mat@(W@distinct)
        row.update(noise=noise,limit=upper,maximum=distinct.max(),
                   raw=np.sum((500*distinct/noise)**2),partial=np.sum((500*residual/noise)**2))
        for deg in [0,-45,45,-90,90]:
            signal = .5*day-.5*np.cos(angle-np.deg2rad(deg))
            u = W@signal
            row[f'd_s{deg}'],row[f'n_s{deg}'] = u[-2:]
            if not deg:
                np.testing.assert_allclose(u[-2:],np.array([.5,1.])+(W@distinct)[-2:],atol=1.e-9)
    return row


def window(f,r,others,restore=False,details=False):
    file = path(f.kepid,f.quarter)
    if restore:
        assert fetch(f.kepid,f.quarter).get('sha256')==f.sha256
    assert hashlib.sha256(file.read_bytes()).hexdigest()==f.sha256
    with fits.open(file) as h:
        a = h[1].data
        mask = (h[2].data&2)!=0
        crowd = h[1].header.get('CROWDSAP',np.nan)
        meta = dict(kepid=f.kepid,quarter=f.quarter,channel=int(f.channel),crowd=crowd)
        if not crowd>=.8 or not mask.any():
            return dict(**meta,status='aperture'),[]
        t = a['TIME'].astype(float)
        y = a['FLUX'][:,mask].astype(float).sum(axis=1)
        if details:
            error = np.sqrt((a['FLUX_ERR'][:,mask].astype(float)**2).sum(axis=1))
            cad = a['CADENCENO'].astype(int)
        keep = (a['QUALITY']==0)&np.isfinite(t)&np.isfinite(y)
    for planet in others.itertuples():
        if planet.koi_period>0 and planet.koi_duration>0 and np.isfinite(planet.koi_time0bk):
            phase = (t-planet.koi_time0bk)/planet.koi_period
            keep &= abs(phase-np.rint(phase))*planet.koi_period>.75*planet.koi_duration/24+DT/2
    phase = (t[keep]-r.koi_time0bk)/r.koi_period
    n = np.floor(phase).astype(int)
    use = y[keep]
    noise = None
    if details and len(use):
        delta = np.diff(use)[np.diff(cad[keep])==1]
        mad = np.median(abs(delta-np.median(delta)))*1.4826/np.sqrt(2.)
        noise = max(mad,np.nanmedian(error[keep]))*1.e6/(np.median(use)*crowd)
        assert np.isfinite(noise) and noise>0
    out = []
    for cycle in np.unique(n):
        k = n==cycle
        if not np.median(use[k])>0:
            continue
        x = phase[k]-cycle-.5
        flux = (use[k]/np.median(use[k])-1)*1.e6/crowd
        row = estimate(x,flux,r,noise)
        if row is not None:
            out.append(dict(**meta,cycle=cycle,**row))
    return dict(**meta,status='ok' if len(out)>=4 else 'few',usable=len(phase),
                orbits=len(np.unique(n)),fitted=len(out)),out


def run(later,restore):
    files,catalog,raw = metadata(restore)
    text = catalog.to_csv(index=False,float_format='%.13g')
    if not later:
        (ROOT/'catalog.csv').write_text(text)
    else:
        assert (ROOT/'catalog.csv').read_text()==text
    allrows,cover = [],[]
    for i,r in enumerate(catalog.itertuples()):
        rows = files[(files.kepid==r.kepid)&((files.quarter>5)==later)]
        others = raw[(raw.kepid==r.kepid)&(raw.koi_disposition!='FALSE POSITIVE')]
        for f in rows.itertuples():
            c,e = window(f,r,others,restore and later)
            cover.append(c)
            allrows.extend(e)
        if i%10==0:
            print(i+1,len(catalog),len(allrows),flush=True)
    label = 'late' if later else 'early'
    pd.DataFrame(cover).to_csv(ROOT/f'{label}_coverage.csv',index=False,float_format='%.13g')
    pd.DataFrame(allrows).to_csv(ROOT/f'{label}_orbits.csv.gz',index=False,float_format='%.13g',
                                 compression=dict(method='gzip',mtime=0))
    print(len(catalog),len(cover),len(allrows),pd.DataFrame(cover).status.value_counts())


if __name__=='__main__':
    run('--late' in sys.argv,'--restore' in sys.argv)
