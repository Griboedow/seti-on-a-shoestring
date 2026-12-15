"""Fit unWISE W3/W4 cores and check LHS 1817 against empirical point sources."""
import io
import tarfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates,shift
from audit import objects,DATA,ROOT
from centroids import centers

LHS=1005873614080407296
YY,XX=np.mgrid[-13:14,-13:14]
RR=np.hypot(XX,YY)

def image(r):
    p=DATA/f'{r.id}.fits'
    if p.exists():
        return p
    params=dict(version='allwise',ra=f'{r.ra10:.7f}',dec=f'{r.dec10:.7f}',size=72,
                bands='34',file_img_m='on')
    for i in range(3):
        try:
            res=requests.get('https://unwise.me/cutout_fits',params=params,timeout=60)
            res.raise_for_status()
            bands={}
            with tarfile.open(fileobj=io.BytesIO(res.content)) as archive:
                for f in archive.getmembers():
                    if not f.isfile() or not f.name.endswith('img-m.fits'):
                        continue
                    k=f.name.split('-')[-3]
                    a,h=fits.getdata(io.BytesIO(archive.extractfile(f).read()),header=True)
                    if k not in bands or a.size>bands[k][0].size:
                        bands[k]=(a,h)
            assert set(bands)=={'w3','w4'}
            fits.HDUList([fits.PrimaryHDU(*bands['w3']),fits.ImageHDU(*bands['w4'])]).writeto(p)
            return p
        except Exception:
            if i==2:
                raise

def fit(im,psf,delta,rad=6):
    use=RR<=rad
    x=np.stack([psf[use],shift(psf,delta,order=3)[use],np.ones(use.sum()),XX[use],YY[use]],axis=1)
    a,b=np.linalg.lstsq(x,im[use],rcond=None)[0][:2]
    return a,b

def run():
    d=pd.read_csv(ROOT/'scores.csv')
    a=objects()
    t=d[d.id==LHS].iloc[0]
    q=d[d.primary&~d.id.isin(a.id)].copy()
    q['cost']=((q.w3mpro-t.w3mpro)/.55)**2+((q.w4mpro-t.w4mpro)/.65)**2+((q.beta.abs()-abs(t.beta))/30)**2
    control=q.nsmallest(30,'cost')
    p=pd.concat([a,control]).reset_index(drop=True)
    companion=pd.read_csv(ROOT/'allwise.csv').query('id == @LHS').sort_values('offset').iloc[1]
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(image,p.itertuples()))
    results=[]
    blends=[]
    for band in [3,4]:
        ims={}
        for r in p.itertuples():
            arr,h=fits.getdata(DATA/f'{r.id}.fits',band-3,header=True)
            s=centers(arr,h,r.ra10,r.dec10,band)
            w=WCS(h)
            x,y=w.world_to_pixel_values(r.ra10,r.dec10)
            mag=getattr(r,f'w{band}mpro')
            im=map_coordinates(arr,[y+YY,x+XX],order=3)
            ims[r.id]=(im-np.median(im[RR>9]))/10**(.4*(h['MAGZP']-mag))
            if r.id==LHS:
                nx,ny=w.world_to_pixel_values(companion.ra,companion.dec)
                delta=np.array([ny-y,nx-x])
            results.append(dict(id=r.id,control=r.id in set(control.id),band=band,mag=mag,**s))
        templates=np.array([ims[k] for k in control.id])
        assert np.isfinite(templates).all()
        for radius in [5,6,7]:
            ts,tn=fit(ims[LHS],np.median(templates,axis=0),delta,radius)
            vals=[fit(v,np.median(np.delete(templates,i,axis=0),axis=0),delta,radius)
                  for i,v in enumerate(templates)]
            cs,cn=np.array(vals).T
            blends.append(dict(band=band,radius=radius,target=ts,neighbor=tn,
                               control_med=np.median(cs),control_n05=np.quantile(cn,.05),
                               control_n95=np.quantile(cn,.95),recovered_delta=t[f'delta{band}']+
                               2.5*np.log10(ts/np.median(cs))))
    z=pd.DataFrame(results)
    z.to_csv(ROOT/'centroids.csv',index=False,float_format='%.8g')
    b=pd.DataFrame(blends)
    b.to_csv(ROOT/'blend.csv',index=False,float_format='%.8g')
    print(z[~z.control].round(3).to_string(index=False))
    print(z[z.control].groupby('band').offset.quantile([.50,.95,1]))
    print(b.round(3).to_string(index=False))
if __name__=='__main__':
    run()
