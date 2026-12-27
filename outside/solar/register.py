"""Measure the stellar coordinate solution with the target excluded."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import get_sun
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
SCR=HERE/'scratch'
TARGET=6254212221163830016


def catalog():
    g=pd.read_csv(SCR/'gaia.csv').sort_values(['phot_g_mean_mag','source_id'])
    # Keep bright registration stars and a local sample for the aperture check.
    near=np.hypot((g.ra-234.27558)*.945,g.dec+19.14294)<1.5
    return g[(g.phot_g_mean_mag<9.5)|near].reset_index(drop=True)


def projection(stars,ra,dec):
    a,d=np.deg2rad(stars[['ra','dec']].values).T
    den=np.sin(dec)*np.sin(d)+np.cos(dec)*np.cos(d)*np.cos(a-ra)
    u=np.cos(d)*np.sin(a-ra)/den
    v=(np.cos(dec)*np.sin(d)-np.sin(dec)*np.cos(d)*np.cos(a-ra))/den
    return np.rad2deg(np.stack([u,v],axis=1))*3600/56


def basis(xy):
    x,y=xy.T/400
    return np.column_stack([np.ones(len(x)),x,y,x*x,y*y,x*y,x*(x*x+y*y),y*(x*x+y*y)])


def peaks(a):
    smooth=gaussian_filter(a,.75)-gaussian_filter(a,2.4)
    r,c=np.indices(a.shape)
    radius=np.hypot(r-533,c-518)
    is_peak=(smooth==maximum_filter(smooth,7))&(radius>100)&(radius<480)
    ids=np.argsort(-smooth[is_peak])[:600]
    x,y=c[is_peak][ids],r[is_peak][ids]
    # Subpixel peak from a parabola about the maximum on each axis.
    def delta(m,p):
        b=smooth[y,x]
        return .5*(m-p)/np.minimum(m+p-2*b,-1.e-10)
    xc=x+delta(smooth[y,x-1],smooth[y,x+1])
    yc=y+delta(smooth[y-1,x],smooth[y+1,x])
    return np.column_stack([xc,yc])


def solve(arg):
    rec,stars,ra,dec=arg
    data=fits.getdata(SCR/rec.name).astype(np.float32)
    obs=peaks(data)
    xy=projection(stars,ra,dec)
    radius=np.linalg.norm(xy,axis=1)
    target=stars.index[stars.source_id==TARGET].item()
    ok=(radius>135)&(radius<445)&(np.linalg.norm(xy-xy[target],axis=1)>15)
    candidates=np.flatnonzero(ok)[:160]
    # Every third of the 60 brightest references reserved before fitting.
    test=candidates[:60:3]
    fit=np.setdiff1d(candidates,test)
    # Blind field alignment of one frame per block gave -15 and -14 degrees.
    t=np.deg2rad(-15.+.5*(rec.mjd-58071.))
    pred=xy@np.array([[np.cos(t),np.sin(t)],[np.sin(t),-np.cos(t)]])+[518,535]
    mat=basis(xy)
    tree=cKDTree(obs)
    for it,cut in enumerate([8,5,3,2,1.6]):
        d,idx=tree.query(pred[fit])
        # Do not let two catalog stars share the same peak.
        nearest=np.argsort(d)
        take=nearest[np.unique(idx[nearest],return_index=True)[1]]
        use=take[d[take]<cut]
        ncol=3 if it<2 else 8
        if len(use)<15:
            return dict(name=rec.name,train=len(use),valid=False),None
        coef=np.linalg.lstsq(mat[fit[use],:ncol],obs[idx[use]],rcond=None)[0]
        pred=mat[:,:ncol]@coef
    dist=tree.query(pred[test])[0]
    train=np.linalg.norm(pred[fit[use]]-obs[idx[use]],axis=1)
    position=pred[target]
    row=dict(name=rec.name,train=len(use),med_train=np.median(train),
             held=len(test),held_close=sum(dist<1.5),med_held=np.median(dist),
             x=position[0],y=position[1],radius=radius[target],
             valid=bool(np.median(dist)<1.5 and 105<radius[target]<448))
    row.update({f'r{k:02d}':v for k,v in enumerate(dist)})
    return row,pred


def main():
    g=catalog()
    g.to_csv(HERE/'stars.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    tab=pd.read_csv(HERE/'frames.csv')
    sun=get_sun(Time(tab.mjd.to_numpy(),format='mjd',scale='utc'))
    args=[(r,g,a,d) for r,a,d in zip(tab.itertuples(),sun.ra.rad,sun.dec.rad)]
    with ThreadPoolExecutor(3) as pool:
        out=list(pool.map(solve,args))
    s=pd.DataFrame([r for r,p in out])
    s.to_csv(HERE/'astrometry.csv',index=False,float_format='%.10g')
    print(s[['train','med_train','held_close','med_held','x','y','radius']].describe().round(3))
    print(pd.crosstab(tab.block,s.valid))
    loc=np.array([p if p is not None else np.full((len(g),2),np.nan) for row,p in out])
    np.save(SCR/'positions.npy',loc)


if __name__=='__main__':
    main()
