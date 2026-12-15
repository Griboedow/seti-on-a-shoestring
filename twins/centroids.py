"""Fit the image core independently of the catalogue's multiband centroid."""
import concurrent.futures as cf
import numpy as np
import pandas as pd
from astropy.wcs import WCS
from astropy.io import fits
from scipy.optimize import least_squares
from fetch import DATA, ROOT, load
from followup import targets, get_image
from search import subset

def centers(img,header,ra,dec,band):
    w=WCS(header)
    px,py=w.world_to_pixel_values(ra,dec)
    yy,xx=np.indices(img.shape)
    x=xx-px
    y=yy-py
    r=np.hypot(x,y)
    ann=img[(r>8)&(r<14)]
    bg=np.nanmedian(ann)
    noise=1.4826*np.nanmedian(np.abs(ann-bg))
    sigma=1.0 if band==3 else 1.85
    use=(r<4*sigma)&np.isfinite(img)
    d=(img[use]-bg)/noise
    x=x[use]
    y=y[use]
    def fun(p):
        a,dx,dy,s,b,u,v=p
        return d-a*np.exp(-((x-dx)**2+(y-dy)**2)/(2*s**2))-b-u*x-v*y
    fit=least_squares(fun,[max(1,d.max()),0,0,sigma,0,0,0],
                      bounds=([0,-3,-3,.65*sigma,-np.inf,-np.inf,-np.inf],
                              [np.inf,3,3,1.65*sigma,np.inf,np.inf,np.inf]))
    peak,dx,dy,width=fit.x[:4]
    dra,ddec=w.pixel_scale_matrix@np.array([dx,dy])*3600
    pix=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600
    return {'offset':np.hypot(dra,ddec),'east':dra,'north':ddec,'width':2.355*width*pix,
            'peak':peak,'core_rms':np.std(fit.fun),'pix':pix}

def controls():
    p=ROOT/'centroid_controls.csv'
    if not p.exists():
        _,_,_,v,_=subset(load('stars'),load('systems'))
        # Compare suspect W3 excesses to stars of similar observed W3 brightness
        # and exposure depth. Keep separate sky positions and use no W3 offset cuts.
        q=pd.read_csv(ROOT/'pair_scores.csv')
        cases=q.loc[q.in_primary & q.excess_2]
        rows=[]
        for r in cases.itertuples():
            dist=(((v.W3mag-r.W3mag_2)/.4)**2+((v.e_W3mag-r.e_W3mag_2)/.012)**2+
                  ((v.beta.abs()-abs(r.beta_2))/20)**2+((v.lat.abs()-abs(r.lat_2))/30)**2)
            for i,z in v.loc[dist.nsmallest(30).index].iterrows():
                rows.append(dict(id=i,match=r.SourceID2,ra10=z.RA_ICRS-5.5*z.pmRA/3.6e6/np.cos(np.radians(z.DE_ICRS)),
                                 dec10=z.DE_ICRS-5.5*z.pmDE/3.6e6,W3=z.W3mag,e_W3=z.e_W3mag))
        pd.DataFrame(rows).to_csv(p,index=False)
    return pd.read_csv(p)

def run():
    c=controls()
    d=targets()
    pool=c.drop_duplicates('id').copy()
    with cf.ThreadPoolExecutor(3) as ex:
        list(ex.map(get_image,pool.itertuples()))
    results=[]
    for r in pd.concat([d[['id','ra10','dec10','W3']],pool[['id','ra10','dec10','W3']]]).itertuples():
        path=DATA/f'{r.id}_w34.fits'
        row={'id':r.id,'W3':r.W3}
        with fits.open(path) as hdus:
            for j,hdu in enumerate(hdus):
                stats=centers(hdu.data,hdu.header,r.ra10,r.dec10,j+3)
                row.update({name+str(j+3):val for name,val in stats.items()})
        results.append(row)
    z=pd.DataFrame(results).set_index('id')
    z.to_csv(ROOT/'centroid_results.csv',float_format='%.7g')
    print(z.loc[d.id].round(3).to_string())
    for name,q in c.groupby('match'):
        print(name,'W3 offset',z.at[name,'offset3'],'calibrators',
              z.loc[q.id,'offset3'].quantile([.50,.95,1]).round(3).to_dict(),
              'number as large',int((z.loc[q.id,'offset3']>=z.at[name,'offset3']).sum()))

if __name__=='__main__':
    run()
