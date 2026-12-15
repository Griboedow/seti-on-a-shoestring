"""Retrieve the ten moon-clean WISE frames and catalogue positions for HD 202410."""
import concurrent.futures as cf
from pathlib import Path
import gzip
import io
import time
import requests
import pandas as pd
from astropy.io import fits

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
TWINS=ROOT.parent/'twins'
A=6790307049748417792
B=6790307118467895040
BASE='https://irsa.ipac.caltech.edu/ibe/data/wise/allsky/4band_p1bm_frm'

def get(url,params):
    for i in range(3):
        try:
            r=requests.get(url,params=params,timeout=(15,75))
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if i==2:
                raise
            time.sleep(i+2)

def visits():
    v=pd.read_csv(TWINS/'exposures.csv')
    return v[(v.id==B)&v.usable&(v.bands==4)].sort_values('mjd')

def name(r,band):
    return f'{r.scan_id}{r.frame_num:03d}-w{band}-int-1b.fits'

def fetch_frame(r,band):
    stem=name(r,band)
    dest=DATA/(stem+'.gz')
    if not dest.exists():
        url=f'{BASE}/{r.scan_id[-2:]}/{r.scan_id}/{r.frame_num:03d}/{stem}'
        body=get(url,dict(center='319.11467,-28.50478',size='96pix'))
        if body[:2]==b'\x1f\x8b':
            body=gzip.decompress(body)
        img=fits.getdata(io.BytesIO(body))
        assert img.ndim==2 and max(img.shape)<=100
        dest.write_bytes(gzip.compress(body,mtime=0))
    return dest

def local_catalogues():
    for src in ['II/349/ps1','I/355/gaiadr3','II/367/vhs_dr5','II/379/smssdr4','II/335/galex_ais']:
        p=DATA/(src.replace('/','_')+'.tsv')
        if not p.exists():
            lines=get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',
                      {'-source':src,'-c':'319.11300 -28.49888','-c.rs':55,
                       '-out.add':'_r','-out.max':100,'-out.all':''})
            assert b'#INFO\tError=' not in lines
            p.write_bytes(lines)
        print(src,sum(1 for line in p.read_text(encoding='utf-8').splitlines()
                      if line.strip() and line.strip()[0].isdigit()),flush=True)

def photometry():
    for radius,label in [(55,'allwise'),(150,'nearby')]:
        p=DATA/(label+'.tbl')
        if not p.exists():
            p.write_bytes(get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',
                dict(catalog='allwise_p3as_psd',spatial='cone',objstr='319.113 -28.49888',
                     radius=radius,radunits='arcsec',outfmt=1,
                     selcols='designation,ra,dec,w1mpro,w2mpro,w3mpro,w4mpro,w3snr,w4snr,w3flux,w3sigflux,w4flux,w4sigflux,cc_flags')))
    for band in [2,3,4]:
        p=DATA/f'RSR-W{band}.txt'
        if not p.exists():
            p.write_bytes(get('https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/'+p.name,{}))
    p=DATA/'alpha_lyr_stis_011.fits'
    if not p.exists():
        p.write_bytes(get('https://ssb.stsci.edu/cdbs/calspec/'+p.name,{}))
    p=DATA/'field.tbl'
    if not p.exists():
        p.write_bytes(get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',
            dict(catalog='allwise_p3as_psd',spatial='cone',objstr='319.113 -28.49888',radius=1800,
                 radunits='arcsec',outfmt=1,selcols='designation,ra,dec,w1mpro,w2mpro,w3mpro,w3snr,cc_flags,ext_flg',
                 constraints='w3mpro < 12.5 and w3snr >= 3')))

def run():
    with cf.ThreadPoolExecutor(2) as ex:
        jobs=[ex.submit(fetch_frame,r,b) for r in visits().itertuples() for b in (2,3)]
        for job in jobs:
            print(job.result().name,flush=True)
    local_catalogues()
    photometry()

if __name__=='__main__':
    run()
