"""Sky-subtracted sums at fixed WCS positions, without catalog flux fitting."""
import gzip
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.special import ndtr

from retrieve import ROOT,SCR,PRIOR,FRAMES,FILES,fetch,pd

sys.path.insert(0,str(PRIOR))
from shared import apparent

TARGET="J060529.81+604914.2"
BAD=(1<<19)-1
SAT=BAD-(1<<10)+1
RADII=[2.,3.5,5.]
warnings.filterwarnings("ignore",category=FITSFixedWarning)


def area(x,y,r):
    """Signed intersection of a radius-r disk and rectangle from 0,0 to x,y."""
    a=np.minimum(abs(x),r)
    b=np.minimum(abs(y),r)
    m=np.minimum(a,np.sqrt(np.maximum(r*r-b*b,0)))
    def prim(z):
        return .5*(z*np.sqrt(np.maximum(r*r-z*z,0))+r*r*np.arcsin(z/r))
    return np.sign(x*y)*(m*b+prim(a)-prim(m))


def weight(dx,dy,r):
    a=area(dx+.5,dy+.5,r)-area(dx-.5,dy+.5,r)
    b=area(dx+.5,dy-.5,r)-area(dx-.5,dy-.5,r)
    w=(a-b).clip(0,1)
    w[w<1e-10]=0
    np.testing.assert_allclose(w.sum(axis=(-2,-1)),np.pi*r*r,atol=1e-8,rtol=0.)
    return w


def normal(u,fwhm=2.3):
    sig=fwhm/np.sqrt(8*np.log(2))
    return ndtr((u+.5)/sig)-ndtr((u-.5)/sig)


def load(frame):
    name=f"{frame.scan_id}{frame.frame_num:03d}-w2"
    im,h=fits.getdata(SCR/f"{name}-int-1b.fits",header=True,memmap=False)
    m=fits.getdata(SCR/f"{name}-msk-1b.fits.gz",memmap=False)
    assert im.shape==m.shape
    return im,m.astype(np.int64),WCS(h)


def extract(frame,stars,reader=load,fwhm=2.3):
    im,m,wcs=reader(frame)
    pos=stars[["ra","dec"]].to_numpy().copy()
    pos[stars.designation==TARGET]=apparent(frame.mjd)
    x,y=wcs.all_world2pix(pos,0,quiet=True).T
    keep=(x>=12)&(y>=12)&(x<=im.shape[1]-13)&(y<=im.shape[0]-13)
    d=stars[keep][["designation","role","w2mpro"]].copy()
    d["index"]=frame.Index
    d["x"],d["y"]=x[keep],y[keep]
    x,y=x[keep,None,None],y[keep,None,None]
    ix=np.rint(x).astype(int)+np.arange(-12,13)[None,None,:]
    iy=np.rint(y).astype(int)+np.arange(-12,13)[None,:,None]
    dx,dy=ix-x,iy-y
    distance=np.hypot(dx,dy)
    data=im[iy,ix].astype(float)
    flags=m[iy,ix]
    bad=((flags&BAD)!=0)|~np.isfinite(data)
    valid=(distance>=8)&(distance<=12)&~bad
    sky=np.nanmedian(np.where(valid,data,np.nan),axis=(1,2))
    d["nsky"]=valid.sum(axis=(1,2))
    d["sky"]=sky
    d["saturated"]=(((flags&SAT)!=0)&(distance<2)).sum(axis=(1,2))
    source=np.where(bad,0.,data-sky[:,None,None])
    # Sky samples are outside the 7.5-pixel injection support.
    kernel=normal(dx,fwhm)*normal(dy,fwhm)*(distance<=7.5)
    kernel/=kernel.sum(axis=(1,2),keepdims=True)
    for r in RADII:
        w=weight(dx,dy,r)
        nbad=((w>0)&bad).sum(axis=(1,2))
        flux=(w*source).sum(axis=(1,2))
        d[f"bad{r}"]=nbad
        d[f"sum{r}"]=np.where((d.nsky>=100)&(nbad==0)&(flux>0),flux,np.nan)
        d[f"gain{r}"]=(w*kernel).sum(axis=(1,2))
    return d


if __name__=="__main__":
    for row in FILES.itertuples():
        fetch(row)
    stars=pd.read_csv(PRIOR/"stars.csv")
    stars=stars[stars.cal2|stars.test2|(stars.designation==TARGET)].copy()
    stars["role"]=np.select([stars.cal2,stars.test2],["cal","test"],default="target")
    table=pd.concat([extract(f,stars) for f in FRAMES.itertuples()])
    data=table.to_csv(index=False,float_format="%.12g").encode()
    (ROOT/"apertures.csv.gz").write_bytes(gzip.compress(data,mtime=0))
    print(table.groupby("role")[["sum2.0","sum3.5","sum5.0"]].count())
    print(table[table.role=="target"].to_string(index=False))
