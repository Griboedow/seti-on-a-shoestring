"""Fit W3 flux at the star and the nearest additional Legacy Survey position.

Control stamps form empirical point-source templates. Recover injected blends
with leave-one-out templates so a star never supplies its own fitting kernel.
"""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates,shift
from fetch import DATA,ROOT

YY,XX=np.mgrid[-11:12,-11:12]
RR=np.hypot(XX,YY)

def stamp(r):
    a,h=fits.getdata(DATA/f'{r.id}_w34.fits',header=True)
    w=WCS(h)
    x,y=w.world_to_pixel_values(r.ra10,r.dec10)
    img=map_coordinates(a,[y+YY,x+XX],order=3)
    bg=np.median(img[(RR>7)&(RR<10)])
    flux=10**(.4*(h['MAGZP']-r.W3))
    return (img-bg)/flux,w,x,y

def fit(img,psf,offset,radius):
    use=(RR<=radius)
    alt=shift(psf,offset,order=3)
    X=np.stack([psf[use],alt[use],np.ones(use.sum()),XX[use],YY[use]],axis=1)
    coeff=np.linalg.lstsq(X,img[use],rcond=None)[0]
    resid=img[use]-X@coeff
    return dict(star=coeff[0],neighbor=coeff[1],rms=np.std(resid))

def run():
    d=pd.read_csv(ROOT/'targets.csv')
    controls=pd.read_csv(ROOT/'centroid_controls.csv')
    l=pd.read_csv(ROOT/'legacy.csv')
    rows=[]
    summary=[]
    for r in d.loc[(d.excess>=.2)&d.id.isin(l.id)].itertuples():
        neighbor=l[(l.id==r.id)&(l.ref_id!=r.id)].sort_values('offset').iloc[0]
        arr,w,x,y=stamp(r)
        nx,ny=w.world_to_pixel_values(neighbor.ra,neighbor.dec)
        offset=(ny-y,nx-x)
        c=controls[controls.match==r.id]
        templates=np.array([stamp(v)[0] for v in c.itertuples()])
        assert len(templates)==30 and np.isfinite(templates).all()
        f=1-10**(-.4*r.excess)
        for radius in [4.5,5.5,6.5]:
            t=fit(arr,np.median(templates,axis=0),offset,radius)
            rows.append(dict(id=r.id,radius=radius,kind='target',source=r.id,**t))
            summary_row=dict(id=r.id,radius=radius,neighbor_arcsec=2.75*np.hypot(*offset),
                             excess_fraction=f,**t)
            for kind in ['centered','displaced']:
                values=[]
                for j,img in enumerate(templates):
                    psf=np.median(np.delete(templates,j,axis=0),axis=0)
                    model=img if kind=='centered' else (1-f)*img+f*shift(img,offset,order=3)
                    z=fit(model,psf,offset,radius)
                    values.append(z)
                    rows.append(dict(id=r.id,radius=radius,kind=kind,source=c.id.iloc[j],**z))
                v=pd.DataFrame(values)
                for k in ['star','neighbor','rms']:
                    for name,u in zip(['lo','med','hi'],v[k].quantile([.05,.5,.95])):
                        summary_row[k+'_'+kind+'_'+name]=u
                if kind=='centered':
                    summary_row['recovered_delta']=r.excess+2.5*np.log10(t['star']/v.star.median())
                else:
                    summary_row['as_low_as_target']=int((v.neighbor<=t['neighbor']).sum())
            summary.append(summary_row)
    pd.DataFrame(rows).to_csv(ROOT/'blend_controls.csv',index=False,float_format='%.8g')
    s=pd.DataFrame(summary)
    s.to_csv(ROOT/'blend_summary.csv',index=False,float_format='%.8g')
    print(s[['id','radius','neighbor_arcsec','excess_fraction','star','neighbor',
             'neighbor_centered_lo','neighbor_centered_hi','neighbor_displaced_lo',
             'neighbor_displaced_hi','as_low_as_target','recovered_delta']].round(3).to_string(index=False))

if __name__=='__main__':
    run()
