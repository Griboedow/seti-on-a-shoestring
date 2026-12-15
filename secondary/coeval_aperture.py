"""Use simple apertures as a check independent of the primary's profile."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from coeval_data import ROOT, STORAGE, visits


def measure(data,xy):
    x,y = xy
    j,i = np.rint(xy).astype(int)
    if min(i,j,1015-i,1015-j)<10:
        return None
    tile = data[i-10:i+11,j-10:j+11].astype(float)
    yy,xx = np.mgrid[i-10:i+11,j-10:j+11]
    d = np.hypot(xx-x,yy-y)
    sky = (d>=5)&(d<=9)&np.isfinite(tile)
    if sky.sum()<120:
        return None
    # Clip bright contaminants in the sky, then remove a tilted local plane.
    m = np.stack([np.ones_like(d),xx-x,yy-y],axis=2)
    for _ in range(3):
        coeff = np.linalg.lstsq(m[sky],tile[sky],rcond=None)[0]
        residual = tile-m@coeff
        scale = 1.4826*np.median(np.abs(residual[sky]-np.median(residual[sky])))
        sky &= np.abs(residual)<=3.5*scale
    core = d<=4.75
    sub = (np.arange(12)+.5)/12.-.5
    a = (xx[core,None,None]-x+sub[None,:,None])**2
    b = (yy[core,None,None]-y+sub[None,None,:])**2
    item = dict(nearest_mask=np.min(d[~np.isfinite(tile)],initial=10.))
    for rad in [2,3,4]:
        weights = ((a+b)<=rad**2).mean(axis=(1,2))
        use = weights>0
        item['r'+str(rad)] = (weights[use]@residual[core][use])/(weights.sum()/(np.pi*rad**2))
    item.update(sky=coeff[0],scale=scale,x=x,y=y)
    return item


def run():
    d = pd.read_csv(ROOT/'coeval_sources.csv',dtype={'Source':str})
    raw = []
    for r in visits().itertuples():
        stars = d[(d.scan_id==r.scan_id)&d.clean]
        for band in [2,3]:
            p = STORAGE/f'{r.scan_id}{r.frame_num:03d}-w{band}-int-1b.fits'
            data,h = fits.getdata(p,header=True)
            assert h['BUNIT']=='DN'
            pos = WCS(h).all_world2pix(stars[['ra10','dec10']].to_numpy(),0)
            for name,xy in zip(stars.Source,pos):
                row = measure(data,xy)
                if row is not None:
                    row.update(Source=name,scan_id=r.scan_id,band=band,magzp=h['MAGZP'])
                    raw.append(row)
    q = pd.DataFrame(raw)
    q.to_csv(ROOT/'coeval_apertures.csv',index=False,float_format='%.10g')
    print(len(q),'aperture measurements')


if __name__ == '__main__':
    run()
