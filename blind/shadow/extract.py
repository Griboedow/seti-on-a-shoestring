"""Subtract the contemporaneous HST reference, align and cut sky stamps."""
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter as smooth, map_coordinates
from scipy.optimize import least_squares
from astropy.io import fits
from geometry import position, radius
from fetch import HERE, SCR

STEP = .05
NY, NX = 427, 1024
Y, X = np.mgrid[:NY,:NX]
N, E = np.mgrid[-40:41,-40:41]*STEP
SEP = np.hypot(E,N)


def read(row):
    with fits.open(SCR/row['name']) as f:
        h = f[1].header
        p = np.array([h['CRPIX1'],h['CRPIX2']])-1
        a = np.array([[h['CD1_1'],h['CD1_2']],[h['CD2_1'],h['CD2_2']]])*3600
        data = f['SCI'].data.astype(float)*f[0].header['PHOTFLAM']/4.2e-19/row.exptime
        valid = (f['DQ'].data==0) & np.isfinite(data)
        w = smooth(valid.astype(float),.8)
        return smooth(np.where(valid,data,0),.8)/np.maximum(.05,w),w,p,a


def sample(arr,x,y):
    return map_coordinates(arr,[y,x],order=1)


def match(row,ref):
    src,w,p,a = read(row)
    base,v,p0,_ = ref
    np.testing.assert_allclose(p,p0)
    galaxy = p+np.linalg.solve(a,position(row.mjd))
    dx,dy = X-p[0],Y-p[1]
    r = np.hypot(dx,dy)
    m = ((r>50)&(r<155)&(abs(dx)>17)&(dy<75)&(w>.62)&(v>.62)
         &(np.hypot(X-galaxy[0],Y-galaxy[1])>42)&(src>.05)&(base>.1))
    i,j = X[m],Y[m]
    z = src[m]
    scale = np.median(z/base[m])
    u,b = np.zeros(2),np.zeros(2)
    gy,gx = np.gradient(base)
    bg = np.stack([np.ones(len(z)),(100/r[m])**2],axis=1)
    # First-order shifts in detector coordinates. Downweight spikes,
    # large outliers, and pixels dominated by flagged neighbours.
    for _ in range(12):
        h,k = i+u[0],j+u[1]
        q = sample(base,h,k)
        d = z-scale*q-bg@b
        wt = (sample(v,h,k)>.6)/np.hypot(.026+.024*np.abs(z),d)
        model = np.column_stack([scale*sample(gx,h,k),scale*sample(gy,h,k),q,bg])
        inc = np.linalg.lstsq(model*wt[:,None],d*wt,rcond=None)[0]
        u += np.clip(inc[:2],-.5,.5)
        scale += inc[2]
        b += inc[3:]
    # Mask diffraction spikes and wedges as well as insufficient DQ support.
    y,x = np.mgrid[round(galaxy[1])-95:round(galaxy[1])+96,round(galaxy[0])-95:round(galaxy[0])+96]
    left = src[y,x]-scale*sample(base,x+u[0],y+u[1])-b[0]-b[1]*(100/r[y,x])**2
    keep = ((w[y,x]>.48)&(sample(v,x+u[0],y+u[1])>.48)&
            (abs(dx[y,x])>14)&(dy[y,x]<79)&(src[y,x]<4)&
            (abs(abs(dx[y,x])-abs(dy[y,x]))>6))
    def cut(e,n):
        xx,yy = np.einsum('ij,jkl->ikl',np.linalg.inv(a),[e+E,n+N])
        xx += p[0]-x.min()
        yy += p[1]-y.min()
        support = sample(keep.astype(float),xx,yy)
        return np.where(support>.5,sample(left*keep,xx,yy)/np.maximum(.01,support),np.nan)
    stats = dict(name=row['name'],mjd=row.mjd,dx_ref=u[0],dy_ref=u[1],scale=scale,
                 fit_mad=np.median(abs(d)),x_pred=galaxy[0],y_pred=galaxy[1])
    return stats,cut


def local(image):
    # Robustly fit a plane in the outer annulus.
    m = np.isfinite(image)&(SEP>1.)&(SEP<1.6)
    mat = np.stack([np.ones_like(E),E,N],axis=-1)
    a = mat[m]
    z = image[m]
    b = np.zeros(3)
    for _ in range(8):
        wt = 1/np.hypot(.018,z-a@b)
        b = np.linalg.lstsq(a*wt[:,None],wt*z,rcond=None)[0]
    return image-mat@b


def locate(image,offset=(0.,0.),limit=.6):
    # Fit a tilted Gaussian core plus plane. Disk outskirts get lower weight.
    e,n = E-offset[0],N-offset[1]
    m = np.isfinite(image)&(np.hypot(e,n)<limit+.4)
    x,y,z = e[m],n[m],image[m]
    def err(b):
        dx,dy,h,s,t,a,p,q,r = b
        i = ((x-dx)*np.cos(a)+(y-dy)*np.sin(a))/s
        j = ((y-dy)*np.cos(a)-(x-dx)*np.sin(a))/t
        return h*np.exp(-.5*(i*i+j*j))+p+q*x+r*y-z
    b = least_squares(err,[0,0,.2,.17,.1,.6,0,0,0],
                      bounds=([-limit,-limit,.02,.055,.05,-4,-1,-1,-1],
                              [limit,limit,2,.5,.5,4,1,1,1]),
                      loss='soft_l1',f_scale=.025).x
    return b[:2]+offset,b[2]


def main():
    rows = pd.read_csv(HERE/'images.csv')
    allcuts = []
    for group in range(6):
        epoch = rows.iloc[5*group:5*group+5]
        ref = read(epoch.iloc[2])
        for _,row in epoch[epoch.target=='HD-107146'].iterrows():
            stats,cut = match(row,ref)
            stats.update(epoch=group+1)
            allcuts.append((stats,cut))
    first = [local(cut(*position(t['mjd']))) for t,cut in allcuts[:8]]
    center,_ = locate(np.ma.median(np.ma.masked_invalid(first),axis=0).filled(np.nan))
    print('2017 anchor correction in arcsec',center)
    stacks,west,east = [],[],[]
    for stats,cut in allcuts:
        pred = position(stats['mjd'])+center
        off,peak = locate(local(cut(*pred)),limit=.12)
        a = local(cut(*(pred+off)))
        valid = np.mean(np.isfinite(a[SEP<=.9]))
        stats.update(east=pred[0],north=pred[1],r_au=radius(*pred),core_e=off[0],
                     core_n=off[1],core_amplitude=peak,fraction=valid)
        inner = np.s_[20:61,20:61]
        stacks.append(a[inner])
        west.append(cut(*(pred+off+[-1.8,0]))[inner])
        east.append(cut(*(pred+off+[1.8,0]))[inner])
    out = pd.DataFrame([s for s,_ in allcuts])
    print(out.round(3).to_string(index=False))
    out.to_csv(HERE/'alignment.csv',index=False,float_format='%.12g')
    def cube(arr):
        return np.asarray(arr,'f4').reshape(6,4,41,41)
    np.savez_compressed(HERE/'stamps.npz',rolls=cube(stacks),west=cube(west),east=cube(east),
                        x=E[inner],y=N[inner],anchor=center)


if __name__=='__main__':
    main()
