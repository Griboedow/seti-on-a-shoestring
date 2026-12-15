"""Use the Newton 2014 K order, calibrated within that single SpeX order."""
import hashlib
import io
import re
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy import units as u
from sampling import ROOT,SCR,d3_metadata,convolve,d3_ratio,RELEASES,models,raw

MEARTH = 'https://irsa.ipac.caltech.edu/data/IRTF_Extra/MEarth/spectra/'
VIZIER = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
T = 'J0605+6049'
C = 299792.458
session = requests.Session()
manifest = []


def fetch(url,filename):
    dest = SCR/filename
    if not dest.exists():
        for i in range(3):
            try:
                r = session.get(url,timeout=45)
                r.raise_for_status()
                assert 1000<len(r.content)<1_000_000
                dest.write_bytes(r.content)
                time.sleep(2.)
                break
            except requests.RequestException:
                if i==2:
                    raise
                time.sleep(30.)
    data = dest.read_bytes()
    manifest.append(dict(url=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
    return data


def table(source,filename):
    url = requests.Request('GET',VIZIER,params={'-source':source,'-out.max':1500,'-out.all':1}).prepare().url
    content = fetch(url,filename)
    lines = [s for s in content.decode('utf8').splitlines() if s and not s.startswith('#')]
    p = pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t',dtype=str)
    return p.apply(lambda x:x.str.strip())


def eligible():
    index = re.findall('href="([^"]+.fits)"',fetch(MEARTH,'speclist.txt').decode('utf8'))
    q = table('J/AJ/147/20/table6','newton.tsv')
    assert len(q)==447
    q['short'] = q.Name.str.removeprefix('LSPM ')
    q['file'] = q.short+'_tc.fits'
    q['ks'] = pd.to_numeric(q.Kmag,errors='coerce')
    single = ~q.file.duplicated(keep=False)&q.file.isin(index)
    q = q[single&(q.SpT=='M5V')&q.ks.notna()].copy()
    q['dk'] = abs(q.ks-q.loc[q.short==T,'ks'].item())
    d = q.sort_values(['dk','short']).copy().reset_index(drop=True)
    d['rv'] = pd.to_numeric(d.RV,errors='coerce')
    return d


def plan():
    d = eligible().iloc[:41].copy()
    assert d.short.iloc[0]==T and len(d)==41
    assert d.rv.notna().all()
    return d


def spectrum(r):
    contents = fetch(MEARTH+r.file,r.file)
    a,h = fits.getdata(io.BytesIO(contents),header=True)
    assert h['XUNITS']=='um' and h['YUNITS']=='ergss-1cm-2A-1'
    source = SkyCoord(r.RAJ2000,r.DEJ2000,unit=(u.hourangle,u.deg))
    pointing = SkyCoord(h['RA'],h['DEC'],unit=(u.hourangle,u.deg))
    dist = source.separation(pointing).arcsec
    assert dist<90
    obs = Time(h['DATE_OBS'])
    dt = obs.jyear-2000.
    east,north = source.spherical_offsets_to(pointing)
    propagated = np.hypot(east.arcsec-dt*float(r.pmRA),north.arcsec-dt*float(r.pmDE))
    assert abs(obs.jd-float(r.JD))<1. and propagated<15.
    w,y,e = a[0].astype(float)
    good = np.isfinite(w+y+e)&(y>0)&(e>0)
    w,y,e = w[good],y[good],e[good]
    assert np.all(np.diff(w)>0) and w.min()<2.1 and w.max()>2.35
    return dict(wave=w/(1+r.rv/C),fnu=y*w*w,snr=y/e),dict(utc=h['DATE_OBS'],airmass=h['AIRMASS'],
              file_object=h['OBJECT'],separation_arcsec=dist,propagated_arcsec=propagated)


def head(s):
    w = s['wave']
    flux = s['fnu']*w*w
    ok = s['snr']>4.
    ref = flux[ok&(w>=2.280)&(w<=2.290)]
    co = flux[ok&(w>=2.297)&(w<=2.310)]
    return 1.-np.median(co)/np.median(ref) if min(len(ref),len(co))>=10 else np.nan


def indices(s,points):
    y,w = convolve(s,points)
    y[w<.8] = np.nan
    rec = dict(head=head(s),coverage_min=w.min())
    for r in RELEASES:
        rec['d3_'+r],rec['blue_'+r],rec['red_'+r] = d3_ratio(points,y,r)
    return rec


def model_tests(s,points):
    # Place model spectra at the same good native wavelengths as the archived
    # K order and approximate the spectral resolving power of SpeX.
    w = s['wave']
    keep = (w>2.055)&(w<2.48)
    w = w[keep]
    native = pd.DataFrame(dict(wave=w,bandwidth=w/2000))
    rows = []
    for r in models().itertuples():
        m = raw(r.name)
        if r.family=='IRTF':
            continue
        y,coverage = convolve(m,native)
        assert coverage.min()>.975
        v = dict(wave=w,fnu=y,snr=s['snr'][keep])
        rows.append(dict(name=r.name,**indices(v,points)))
    g = pd.DataFrame(rows)
    g.to_csv(ROOT/'mearth_models.csv',index=False,float_format='%.9g')
    print(g[g.name.isin(pd.read_csv(ROOT/'locked.csv').name)].round(5).to_string(index=False))


def summary(sample):
    rows = []
    for label,q in [('all',sample.iloc[1:]),('closest',sample.iloc[1:21]),
                    ('bright',sample.iloc[1:].nsmallest(20,'ks'))]:
        for col in ['head','d3_dr1','d3_qr3','head_minus150','head_plus150']:
            value = sample[col].iloc[0]
            x = q[col].dropna().to_numpy()
            rows.append(dict(subset=label,measure=col,target=value,n=len(x),median=np.median(x),
                       p16=np.quantile(x,.16),p84=np.quantile(x,.84),low=x.min(),high=x.max(),
                       n_lower=(x<value).sum(),n_higher=(x>value).sum()))
    # Other measurements on a different date and different part of the spectrum.
    v = table('J/ApJS/220/16/table4','terrien.tsv')
    assert len(v)==886
    p = v.loc[v['2MASS']=='06052936+6049231'].index.item()
    for col in ['NCO161','NCO162','NSpT','Ksmag']:
        v[col] = pd.to_numeric(v[col],errors='coerce')
    for key in ['NCO161','NCO162']:
        value = v.loc[p,key]
        x = v.loc[(v.index!=p)&v.NSpT.between(4.62,5.62),key].dropna().to_numpy()
        rows.append(dict(subset='Terrien_5.12pm0.50',measure=key,target=value,n=len(x),median=np.median(x),
                         p16=np.quantile(x,.16),p84=np.quantile(x,.84),low=x.min(),high=x.max(),
                         n_lower=(x<value).sum(),n_higher=(x>value).sum()))
    results = pd.DataFrame(rows)
    results.to_csv(ROOT/'mearth_test.csv',index=False,float_format='%.9g')
    print(results.round(5).to_string(index=False))


def run():
    q,points = plan(),d3_metadata()
    rows = []
    for r in q.itertuples():
        s,h = spectrum(r)
        row = dict(name=r.short,ks=r.ks,rv=r.rv,**h,**indices(s,points))
        for v,suffix in [(-150,'minus150'),(150,'plus150')]:
            shifted = {**s,'wave':s['wave']*(1+v/C)}
            values = indices(shifted,points)
            for col in ['head','d3_dr1','d3_qr3']:
                row[col+'_'+suffix] = values[col]
        rows.append(row)
        if r.short==T:
            print(row,flush=True)
            model_tests(s,points)
    sample = pd.DataFrame(rows)
    sample.to_csv(ROOT/'mearth.csv',index=False,float_format='%.9g')
    summary(sample)
    pd.DataFrame(manifest).to_csv(ROOT/'mearth_sources.csv',index=False)


if __name__=='__main__':
    run()
