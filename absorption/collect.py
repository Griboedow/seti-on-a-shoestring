"""Collect only the stellar grid sections needed for the D5/D6 experiment."""
import bz2
import hashlib
import io
from pathlib import Path
import re
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
RAW = SCR/'raw'
RAW.mkdir(exist_ok=True)
ACES = 'https://phoenix.astro.physik.uni-goettingen.de/data/v2.0/HiResFITS/'
NAME = 'PHOENIX-ACES-AGSS-COND-2011'
BT = 'https://ssb.stsci.edu/trds/grid/phoenix/'
CO = 'https://exomol.com/db/CO/12C-16O/Li2015/12C-16O__Li2015.'
IRTF = 'https://irtf.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/Data/'
TGRID = [2600,2800,3000,3100,3200,3300,3400,3500,3600,3800]
session = requests.Session()
session.headers.update({'User-Agent':'SETI-on-a-Shoestring/1.0 (stellar spectra)',
                        'Accept-Encoding':'identity'})
manifest = []
models = []


def fetch(url,section=None,local=None):
    a,b = section if section else (None,None)
    key = hashlib.sha256((url+str(section)).encode()).hexdigest()[:20]
    path = RAW/(key+'.bin')
    if local is not None and local.exists():
        path = local
    if not path.exists():
        headers = {'Range':f'bytes={a}-{b}'} if section else {}
        for attempt in range(3):
            try:
                with session.get(url,headers=headers,stream=True,timeout=(12,75)) as r:
                    r.raise_for_status()
                    if section:
                        assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-{b}/')
                    data = r.raw.read(13_000_000,decode_content=True)
                assert 0<len(data)<13_000_000 and (not section or len(data)==b-a+1)
                path.write_bytes(data)
                time.sleep(1.)
                break
            except requests.RequestException:
                if attempt==2:
                    raise
                time.sleep(30.)
    data = path.read_bytes()
    manifest.append(dict(url=url,first_byte=a,last_byte=b,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
    return data


def save(name,family,wave,flambda,teff,gravity,metal,alpha,version):
    region = ((wave>3.64)&(wave<5.19))|((wave>1.95)&(wave<2.57))
    good = np.isfinite(wave+flambda)&(flambda>0)&region
    wave,flambda = wave[good],flambda[good]
    assert np.all(np.diff(wave)>0) and wave.min()<2.1 and wave.max()>=4.99
    np.savez(SCR/(name+'.npz'),wave=wave,fnu=flambda*wave**2)
    models.append(dict(name=name,family=family,temperature=teff,logg=gravity,metal=metal,alpha=alpha,
                       n=len(wave),first=wave.min(),last=wave.max(),median_step=np.median(np.diff(wave)),
                       version=version))


def grid():
    for teff in TGRID:
        yield teff,0.
        if 3000<=teff<=3500:
            yield teff,-.5
            yield teff,.5
        if teff==3200:
            yield teff,-1.


def aces():
    url = ACES+'WAVE_'+NAME+'.fits'
    raw = fetch(url)
    w = fits.getdata(io.BytesIO(raw)).astype(float)*1.e-4
    assert len(w)==1569128 and np.all(np.diff(w)>0)
    lo,hi = np.searchsorted(w,[3.64,5.19])
    il,ih = np.searchsorted(w,[1.95,2.57])
    print('Göttingen range',lo,hi,w[lo],w[hi-1],flush=True)
    for teff,z in grid():
        for g in ([4.5,5.,5.5] if teff==3200 and z==0. else [5.]):
            label = '-0.0' if z==0 else f'{z:+.1f}'.replace('+','%2B')
            fname = f'lte{teff:05d}-{g:.2f}{label}.{NAME}-HiRes.fits'
            url = ACES+NAME+'/Z'+label+'/'+fname
            block = fetch(url,(0,2879))
            h = fits.Header.fromstring(block)
            assert b'END     ' in block and h['BITPIX']==-32 and h['NAXIS1']==len(w)
            assert h['PHXTEFF']==teff and h['PHXLOGG']==g and h['PHXM_H']==z
            assert h['BUNIT']=='erg/s/cm^2/cm' and h['PHXALPHA']==0.
            f = np.frombuffer(fetch(url,(2880+4*lo,2880+4*hi-1)),dtype='>f4').astype(float)
            d3 = np.frombuffer(fetch(url,(2880+4*il,2880+4*ih-1)),dtype='>f4').astype(float)
            name = f'aces{teff}_{g:.1f}_{z:+.1f}'
            save(name,'ACES',np.r_[w[il:ih],w[lo:hi]],np.r_[d3,f],teff,g,z,0.,h['PHXVER'])
            print(name,len(f),flush=True)


def bt_url(teff,z):
    band = ('p' if z>0 else 'm')+f'{int(abs(z)*10):02d}'
    return BT+f'phoenix{band}/phoenix{band}_{teff}.fits'


def btsettl():
    data = fetch(bt_url(3200,0.))
    with fits.open(io.BytesIO(data)) as h:
        w = h[1].data['WAVELENGTH'].astype(float)*1.e-4
        offset = h[1].fileinfo()['datLoc']
        width = h[1].header['NAXIS1']
        assert width==112 and offset==11520 and np.all(np.diff(w)>0)
    lo,hi = np.searchsorted(w,[1.95,5.19])
    print('STScI range',lo,hi,w[lo],w[hi-1],flush=True)
    # Other metallicities in this STScI directory use an older 5,000-point
    # spectrum. Keep the two 103,000-row releases to limit resampling effects.
    for teff,z in grid():
        if z not in (0.,-.5):
            continue
        url = bt_url(teff,z)
        solar = teff==3200 and z==0.
        hd = data[:14400] if solar else fetch(url,(0,14399))
        idx = hd.index(b'XTENSION')
        offset = idx+5760
        h = fits.Header.fromstring(hd[:idx])
        ext = fits.Header.fromstring(hd[idx:offset])
        assert b'END     ' in hd[idx+2880:offset] and offset<=14400
        section = (offset+lo*width,offset+hi*width-1)
        body = data[section[0]:section[1]+1] if solar else fetch(url,section)
        assert ext['NAXIS1']==width and ext['NAXIS2']==len(w)
        assert float(h['TEFF'])==teff and float(h['METAL10'])==z
        arr = np.frombuffer(body,dtype='>f8').reshape(-1,14).astype(float)
        axis = arr[:,0]*1.e-4
        # STScI's solar and non-solar releases have distinct wavelength arrays.
        assert np.all(np.diff(axis)>0) and axis[0]<2.04 and axis[-1]>5.11
        for g in [4.5,5.,5.5]:
            idx = 1+round(g*2)
            assert ext[f'TTYPE{idx+1}']==f'g{round(10*g):02d}'
            name = f'bt{teff}_{g:.1f}_{z:+.1f}'
            save(name,'BT',axis,arr[:,idx],teff,g,z,float(h.get('ALPHA',0.)),h['MAPKEY'])
        print(url.split('/')[-1],len(arr),flush=True)


def empirical():
    d = pd.read_csv(ROOT.parent/'secondary'/'irtf.csv')
    for r in d[d.coverage_6>=.80].itertuples():
        data = fetch(IRTF+r.file,local=ROOT.parent/'secondary'/'scratch'/r.file)
        assert hashlib.sha256(data).hexdigest()==r.sha256
        a,h = fits.getdata(io.BytesIO(data),header=True)
        assert h['XUNITS']=='um' and h['YUNITS']=='Wm-2um-1'
        w,f,e = a.astype(float)
        region = ((w>3.64)&(w<5.19))|((w>1.95)&(w<2.57))
        ok = np.isfinite(w+f+e)&region&(f>0)&(e>0)
        w,f,e = w[ok],f[ok],e[ok]
        j = np.argsort(w)
        name = r.file[:-5]
        np.savez(SCR/(name+'.npz'),wave=w[j],fnu=(f*w**2)[j],snr=(f/e)[j])
        models.append(dict(name=name,family='IRTF',subtype=r.subtype,n=len(w),first=w.min(),last=w.max(),
                           median_step=np.median(np.diff(w[j]))))
    for ext in ['states','trans']:
        d = fetch(CO+ext+'.bz2')
        (SCR/('co.'+ext)).write_bytes(bz2.decompress(d))


def run():
    empirical()
    aces()
    btsettl()
    source = pd.DataFrame(manifest)
    for key in ['first_byte','last_byte']:
        source[key] = source[key].astype('Int64')
    source.to_csv(ROOT/'sources.csv',index=False)
    pd.DataFrame(models).to_csv(ROOT/'models.csv',index=False,float_format='%.10g')
    print(len(source),'requests, bytes',source.bytes.sum(),flush=True)


if __name__=='__main__':
    run()
