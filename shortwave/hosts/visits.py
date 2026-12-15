"""Use the two opposing 2010 scan directions to test LHS 1817 for W3 offsets."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import io
import warnings
import requests
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import FITSFixedWarning
import numpy as np
import pandas as pd
from images import LHS,centers
from audit import objects,ROOT,DATA

warnings.filterwarnings('ignore',category=FITSFixedWarning)

def catalogues(s):
    results=[]
    for band in [4,3,'field']:
        p=DATA/f'lhs_{band}.tbl'
        if not p.exists():
            opts=dict(spatial='cone',objstr=f'{s.ra10:.8f} {s.dec10:+.8f}',radunits='arcsec',outfmt=1)
            if band=='field':
                opts.update(catalog='allwise_p3as_psd',radius=750,
                            selcols='designation,ra,dec,w1mpro,w2mpro,w3mpro,w4mpro,w3snr,w4snr,w3rchi2,cc_flags,ext_flg',
                            constraints='w3snr > 12 and w2mpro > 6.7 and w3rchi2 < 2')
            else:
                opts.update(catalog=f'allsky_{band}band_p1bs_psd',radius=2.5,
                            selcols='ra,dec,mjd,scan_id,frame_num,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w3snr,w3rchi2,cc_flags,ph_qual,sso_flg,qual_frame,moon_masked')
            v=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',params=opts,timeout=60)
            v.raise_for_status()
            p.write_bytes(v.content)
        t=Table.read(p,format='ascii.ipac').to_pandas()
        if band=='field':
            field=t.sort_values('dist').iloc[:3]
        else:
            t['phase']=band
            results.append(t)
    return pd.concat(results).sort_values('mjd'),field

def download(r,b,s):
    stem=f'{r.scan_id}{r.frame_num:03d}-w{b}-int-1b.fits'
    p=DATA/(stem+'.gz')
    if not p.exists():
        prefix='allsky/4band_p1bm_frm' if r.phase==4 else 'cryo_3band/3band_p1bm_frm'
        url=f'https://irsa.ipac.caltech.edu/ibe/data/wise/{prefix}/{r.scan_id[-2:]}/{r.scan_id}/{r.frame_num:03d}/{stem}'
        for i in range(3):
            try:
                result=requests.get(url,params={'center':f'{s.ra10:.8f},{s.dec10:.8f}','size':'80pix'},timeout=55)
                result.raise_for_status()
                body=result.content
                if body[:2]==b'\x1f\x8b':
                    body=gzip.decompress(body)
                assert fits.getdata(io.BytesIO(body)).ndim==2
                p.write_bytes(gzip.compress(body,mtime=0))
                break
            except Exception:
                if i==2:
                    raise
    return p

def run():
    s=objects().query('id == @LHS').iloc[0]
    d,field=catalogues(s)
    with ThreadPoolExecutor(2) as ex:
        jobs=[ex.submit(download,r,b,s) for r in d.itertuples() for b in [2,3]]
        for j in jobs:
            j.result()
    rows=[]
    for r in d.itertuples():
        for star in field.itertuples():
            vals={}
            for b in [2,3]:
                a,h=fits.getdata(download(r,b,s),header=True)
                # The W2 and W3 cores have similar image widths.
                z=centers(a,h,star.ra,star.dec,3)
                for k,v in z.items():
                    vals[k+str(b)]=v
            rows.append(dict(scan=r.scan_id,frame=r.frame_num,mjd=r.mjd,phase=r.phase,name=star.designation,
                             target_w3mpro=r.w3mpro,target_w3rchi2=r.w3rchi2,target_w3snr=r.w3snr,
                             de=vals['east3']-vals['east2'],dn=vals['north3']-vals['north2'],**vals))
    f=pd.DataFrame(rows)
    f['use']=(f.target_w3rchi2<3)&(f.width2.between(4.,9.))&(f.width3.between(4.,9.))&(f.peak3>3)
    f.to_csv(ROOT/'visits.csv',index=False,float_format='%.9g')
    print(f[f.use].groupby(['name','phase'])[['de','dn','peak3']].agg(['size','median','std']).round(3))

if __name__=='__main__':
    run()
