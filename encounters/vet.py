"""Descriptive blend checks on the strongest double tails in each time arm."""
import hashlib
import io
import tarfile
import time
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS
from astrometry import SCR,HERE,SESSION
from sectors import cache
from geometry import unit

def targets():
    d=pd.read_csv(HERE/'doubles.csv')
    d=pd.concat([d[d.time_kyr<0][:3],d[d.time_kyr>0][:3]],ignore_index=True)
    s=pd.read_parquet(SCR/'stars.parquet').set_index('source_id')
    w=pd.read_parquet(SCR/'wise.parquet').set_index('source_id')
    out=[]
    for k,row in d.iterrows():
        for side in ['a','b']:
            sid=int(row['source_id_'+side])
            star=s.loc[sid]
            ra=star.ra-7*star.pmra/3.6e6/np.cos(np.deg2rad(star.dec))
            dec=star.dec-7*star.pmdec/3.6e6
            out.append(dict(pair=k+1,source_id=sid,wise=w.loc[sid].designation,
                           arm='past' if row.time_kyr<0 else 'future',colour_residual=row['excess_'+side],
                           w3=w.loc[sid].w3mpro,error=w.loc[sid].w3mpro_error,
                           ra10=ra,dec10=dec,ra=star.ra,dec=star.dec,g=star.phot_g_mean_mag))
    return pd.DataFrame(out)

def nearby(stars):
    cond=[f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.8f},{r.dec:.8f},0.005))"
          for r in stars.itertuples()]
    query="SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE "+' OR '.join(cond)
    rows=cache(query,'local_'+hashlib.sha256(query.encode()).hexdigest()[:10])
    assert set(stars.source_id)<=set(rows.source_id)
    v=unit(rows.ra-7*rows.pmra.fillna(0)/3.6e6/np.cos(np.deg2rad(rows.dec)),
           rows.dec-7*rows.pmdec.fillna(0)/3.6e6)[0]
    src=unit(stars.ra10,stars.dec10)[0]
    sep=np.rad2deg(np.linalg.norm(src[:,None,:]-v[None,:,:],axis=2))*3600
    sep[stars.source_id.to_numpy()[:,None]==rows.source_id.to_numpy()[None,:]]=np.inf
    return [dict(gaia_within_7arcsec=int(np.sum(line<7)),
                 nearest_arcsec=line.min() if line.min()<=12 else np.nan,
                 nearest_delta_g=rows.phot_g_mean_mag.iloc[line.argmin()]-r.g if line.min()<=12 else np.nan)
            for r,line in zip(stars.itertuples(),sep)]

def vizier(stars):
    # AllWISE per-band morphology and S/N, independent of the Gaia crossmatch.
    coords=''.join(f'{r.ra10:.8f} {r.dec10:+.8f}\n' for r in stars.itertuples())
    params={'-source':'II/328/allwise','-c':'<<\n'+coords,'-c.rs':8,'-out.add':'_q,_r',
            '-out.max':'unlimited','-out':'AllWISE,chi2W3,nb,na,snr3,ccf,qph'}
    path=SCR/('morphology_'+hashlib.sha256(coords.encode()).hexdigest()[:10]+'.tsv')
    if not path.exists():
        r=SESSION.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=params,timeout=(15,100))
        r.raise_for_status()
        assert b'chi2W3' in r.content
        path.write_bytes(r.content)
    lines=[x for x in path.read_text().splitlines() if x.strip() and not x.startswith('#')]
    rows=[lines[0]]+[x for x in lines[1:] if x.split('\t',1)[0].strip().isdigit()]
    q=pd.read_csv(io.StringIO('\n'.join(rows)),sep='\t',dtype=str).apply(lambda s:s.str.strip())
    q=q.loc[q.AllWISE.str.lstrip('J')==stars.wise.str.lstrip('J').to_numpy()[q._q.astype(int)-1]]
    assert len(q)==len(stars)
    return q.assign(idx=q._q.astype(int)-1).set_index('idx')[['chi2W3','nb','na','snr3','qph']].sort_index()

def fit(a,h,ra,dec):
    w=WCS(h)
    x0,y0=w.world_to_pixel_values(ra,dec)
    yy,xx=np.indices(a.shape)
    x,y=xx-x0,yy-y0
    r=np.hypot(x,y)
    ann=a[(r>8)&(r<17)]
    level=np.nanmedian(ann)
    sigma=np.nanmedian(np.abs(ann-level))*1.4826
    use=(r<4)&np.isfinite(a)
    d=(a[use]-level)/sigma
    x,y=x[use],y[use]
    def err(z):
        scale,dx,dy,width,b,c,e=z
        return d-scale*np.exp(-((x-dx)**2+(y-dy)**2)/(2*width**2))-b-c*x-e*y
    f=least_squares(err,[max(1,d.max()),0,0,1,0,0,0],
           bounds=([0,-3,-3,.65,-np.inf,-np.inf,-np.inf],[np.inf,3,3,1.8,np.inf,np.inf,np.inf]))
    shift=w.pixel_scale_matrix@f.x[1:3]*3600
    return shift,f.x[0],2.355*f.x[3]*np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600

def images(r):
    path=SCR/f'cutout_{r.source_id}.tar.gz'
    if not path.exists():
        params=dict(version='allwise',ra=f'{r.ra10:.7f}',dec=f'{r.dec10:.7f}',size=64,bands='23',file_img_m='on')
        time.sleep(2.)
        response=SESSION.get('https://unwise.me/cutout_fits',params=params,timeout=(20,110))
        response.raise_for_status()
        path.write_bytes(response.content)
    frames={}
    with tarfile.open(path,'r:*') as archive:
        for item in archive.getmembers():
            if item.isfile() and item.name.endswith('img-m.fits'):
                b=item.name.split('-')[-3]
                a,h=fits.getdata(io.BytesIO(archive.extractfile(item).read()),header=True)
                if b not in frames or a.size>frames[b][0].size:frames[b]=a,h
    p2,s2,f2=fit(*frames['w2'],r.ra10,r.dec10)
    p3,s3,f3=fit(*frames['w3'],r.ra10,r.dec10)
    return dict(offset2=np.linalg.norm(p2),offset3=np.linalg.norm(p3),differential_arcsec=np.linalg.norm(p3-p2),
                w3_width_arcsec=f3,w3_peak_over_sky=s3)

def run():
    t=targets()
    n=pd.DataFrame(nearby(t))
    w=vizier(t)
    offsets=pd.DataFrame([images(row) for row in t.itertuples()])
    out=pd.concat([t,n,w,offsets],axis=1)
    out.to_csv(HERE/'blends.csv',float_format='%.8g',index=False,lineterminator='\n')
    print(out[['source_id','arm','colour_residual','error','gaia_within_7arcsec','chi2W3','nb','snr3',
               'differential_arcsec','w3_width_arcsec']].to_string(index=False))

if __name__=='__main__':
    run()
