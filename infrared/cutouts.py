"""Forced W3 photometry at the predicted 2010 position of recent IR movers."""
import io
import tarfile
import time
import concurrent.futures as cf
from pathlib import Path
import requests
from astropy.wcs import WCS
from astropy.io import fits
import numpy as np
import pandas as pd
from analyze import MODELS, TEMP
from fetch import DATA, ROOT, viz, new_list, number

CUTS=DATA/'images'
CUTS.mkdir(exist_ok=True)

def image_path(ra,dec):
    return CUTS/f'W3_{ra:.6f}_{dec:+.6f}.fits'

def get_image(pair):
    ra,dec=pair
    p=image_path(ra,dec)
    if p.exists():
        return
    url=f'https://unwise.me/cutout_fits?version=allwise&ra={ra:.6f}&dec={dec:.6f}&size=96&bands=3&file_img_m=on'
    for i in range(3):
        try:
            response=requests.get(url,timeout=35)
            response.raise_for_status()
            best_size = 0
            with tarfile.open(fileobj=io.BytesIO(response.content)) as archive:
                for member in archive.getmembers():
                    if not member.isfile() or not member.name.endswith('w3-img-m.fits'):
                        continue
                    content=archive.extractfile(member).read()
                    h=fits.getheader(io.BytesIO(content))
                    if h['NAXIS1']*h['NAXIS2']>best_size:
                        best_content=content
                        best_size=h['NAXIS1']*h['NAXIS2']
            if best_size:
                p.write_bytes(best_content)
                return
        except Exception as exc:
            print(ra,dec,str(exc)[:85],flush=True)
            time.sleep(i+1)
    print('Unavailable',p.name,flush=True)

def measure(pair,center=None):
    ra,dec=pair
    p=image_path(ra,dec)
    if not p.exists():
        return (np.nan,)*2
    arr,h=fits.getdata(p,header=True)
    assert h['MAGZP']==22.5
    xc,yc=WCS(h).world_to_pixel_values(*(pair if center is None else center))
    # Identical fractional-pixel phase for the source and all sky apertures.
    x0=int(np.round(xc))
    y0=int(np.round(yc))
    yy,xx=np.mgrid[-9:10,-9:10]
    r=np.hypot(xx+x0-xc,yy+y0-yc)
    aper=r<=3
    ann=(r>=5)&(r<=8)
    def aperture(x,y):
        if x<9 or y<9 or x>=arr.shape[1]-9 or y>=arr.shape[0]-9:
            return np.nan
        v=arr[y+yy,x+xx]
        return float(v[aper].sum()-aper.sum()*np.median(v[ann]))
    sky=[aperture(x0+x,y0+y) for x in range(-35,36,7) for y in range(-35,36,7) if x*x+y*y>=14**2]
    bg=np.nanmedian(sky)
    noise=1.4826*np.nanmedian(np.abs(np.asarray(sky)-bg))
    return aperture(x0,y0)-bg,noise

def frames():
    k=new_list()
    k=k[(k.W1-k.W2>=.6)&(k.PM>=5*k.e_PM)&(k.e_W1<=.22)&(k.e_W2<=.22)].copy()
    # Bright but unsaturated WISE All-Sky detections for the aperture correction.
    cal=viz('luh')
    number(cal,'W3mag e_W3mag _RA _DE')
    cal=cal[(cal.W3mag>=7)&(cal.W3mag<10)&(cal.e_W3mag<=.06)].copy()
    cal=cal.iloc[np.linspace(0,len(cal)-1,24,dtype=int)].copy()
    return k,cal

def run():
    k,cal=frames()
    images=list(zip(cal._RA,cal._DE))+list(zip(k._RA,k._DE))
    print('Image count',len(images),flush=True)
    with cf.ThreadPoolExecutor(3) as ex:
        list(ex.map(get_image,images))
    for d in [cal,k]:
        d['sky_sub'],d['noise']=np.array([measure(pair) for pair in zip(d._RA,d._DE)]).T
    cal['fraction']=cal.sky_sub/10**((22.5-cal.W3mag)/2.5)
    frac=cal.fraction.median()
    print('Aperture fraction median and MAD',frac,(cal.fraction-frac).abs().median(),flush=True)
    cal.to_csv(ROOT/'calibration.csv',index=False)
    k['w3_ap']=k.sky_sub/frac
    k['err']=k.noise/frac
    k['snr']=k.sky_sub/k.noise
    k['T12']=np.interp(k.W1-k.W2,MODELS['W1'][::-1],TEMP[::-1])
    k['pred_mag']=k.W2+np.interp(k.T12,TEMP,MODELS['W3'])
    k['pred']=10**((22.5-k.pred_mag)/2.5)
    k['pred_snr']=k.pred/k.err
    k['J_available']=False
    for b in ['J2MASS','JUHS','JVHS','JDENIS']:
        k['J_available'] |= (k[b].notna()&(k['e_'+b]<=.22))
    cols='CWISE Candid _RA _DE PM e_PM W1 W2 e_W1 e_W2 T12 J_available w3_ap err snr pred_mag pred pred_snr'.split()
    k[cols].sort_values('pred_snr',ascending=False).to_csv(ROOT/'forced_w3.csv',index=False,float_format='%.8g')
    print(k[cols].sort_values('pred_snr',ascending=False).head(6).to_string(index=False))
    print(k.snr.describe(),len(k[~k.J_available]))

if __name__=='__main__':
    run()
