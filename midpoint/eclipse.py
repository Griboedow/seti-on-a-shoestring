"""Estimate the two eclipse centres without opening the test interval."""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from retrieve import STEP

class Skip(Exception):pass

def require(test,reason):
    if not test:raise Skip(reason)

def wrap(x):
    return (x+.5)%1.-.5

def sep(dt,p,b):
    return np.sqrt(b*b+(1-b*b)*np.sin(2*np.pi*dt/p)**2)

def time_at(d,p,b):
    return p*np.arcsin(np.sqrt(np.clip((np.asarray(d)**2-b*b)/(1.-b*b),0.,1.)))/(2*np.pi)

def overlap(d,k):
    """Area in units of the smaller disk. Separation in units of R1 + R2."""
    r=k/(1.+k)
    big=1.-r
    z=np.clip(d,big-r+1.e-12,1.-1.e-12)
    a=np.arccos(np.clip((z*z+big*big-r*r)/(2.*z*big),-1.,1.))
    b=np.arccos(np.clip((z*z+r*r-big*big)/(2.*z*r),-1.,1.))
    area=big*big*(a-.5*np.sin(2.*a))+r*r*(b-.5*np.sin(2.*b))
    return np.where(d>=1.,0.,np.where(d<=big-r,1.,area/(np.pi*r*r)))

def scale(t,f):
    good=np.diff(t)<1.15*STEP
    z=np.diff(f,2)[good[1:]&good[:-1]]
    require(len(z)>=100,'few neighbours')
    noise=1.4826*np.median(np.abs(z-np.median(z)))/np.sqrt(6.)
    require(np.isfinite(noise) and noise>1.e-8,'invalid noise')
    return noise

@dataclass(frozen=True)
class Orbit:
    p:float
    a:float
    c:float
    b:float
    s:float
    k:float
    def centre(self,j):
        return self.c if j else self.a
    def half(self,d=None):
        return time_at(self.s if d is None else d,self.p,self.b)

def guess(t,y,p,mid):
    phase=((t-mid)/p)%1.
    n=256
    i=(n*phase).astype(int)%n
    size=np.bincount(i,minlength=n)
    ok=size>0
    require(ok.sum()>=.80*n,'phase gaps')
    w=np.arange(n)
    f=np.bincount(i,weights=y,minlength=n)[ok]/size[ok]
    q=gaussian_filter1d(np.interp(w,w[ok],f,period=n),3.,mode='wrap')
    ph=(w+.5)/n
    j=q.argmin()
    k=np.argmin(np.where(abs(wrap(ph-ph[j]-.5))<.055,q,np.inf))
    centres=mid+p*wrap(ph[[j,k]])
    return centres,np.clip(np.quantile(q,.80)-q[[j,k]],.004,.90)

def projection(labels,x):
    n=np.bincount(labels)
    dx=x-(np.bincount(labels,weights=x)/n)[labels]
    dxx=np.bincount(labels,weights=dx*dx)
    def out(v):
        a=np.bincount(labels,weights=v)/n
        b=np.bincount(labels,weights=v*dx)/dxx
        return v-a[labels]-b[labels]*dx
    return out

def estimate(t,y,row,mid):
    require(len(t)>=800,'few points')
    p=float(row.Per)
    b=abs(np.cos(np.deg2rad(row.i)))
    h=time_at(row.rsum,p,b)
    noise=scale(t,y)
    centres,dep=guess(t,y,p,mid)
    # Work in windows centred on each approximate minimum.
    d=(t[:,None]-centres)/p
    j=np.argmin(abs(wrap(d)),axis=1)
    n=np.rint(d[np.arange(len(t)),j]).astype(int)
    dx=t-centres[j]-n*p
    ok=abs(dx)<1.60*h
    code=2*(n-n.min())+j
    groups=np.bincount(code[ok],minlength=code.max()+1)
    take=ok&(groups[code]>=1.8*h/STEP)
    for k in range(2):
        require(len(np.unique(n[take&(j==k)]))>=2,'partial eclipse')
    x=dx[take]/h
    _,idx=np.unique(code[take],return_inverse=True)
    trend=projection(idx,x)
    yy=trend(y[take])
    j,n=j[take],n[take]
    # Fit a two-disk profile only to locate contacts. No profile is subtracted
    # before the jump test. Smooth curvature allows for limb and tidal effects.
    def residual(z):
        dt=x*h-z[j]*h-n*z[2]*STEP
        dist=sep(dt,p+z[2]*STEP,b)/z[3]
        a=overlap(dist,z[4])
        model=z[9+j]*x*x-z[5+j]*a*(1.-z[7+j]*np.minimum(1.,dist**2))
        return yy-trend(model)
    start=[0.,0.,0.,row.rsum,.60,*dep,.25,.25,0.,0.]
    lo=[-.55,-.55,-.24,max(b+.005,.75*row.rsum),.09,.0002,.0002,-.12,-.12,-.09,-.09]
    hi=[.55,.55,.24,min(.59,1.25*row.rsum),.999,1.4,1.4,.85,.85,.09,.09]
    opt=least_squares(residual,start,bounds=(lo,hi),loss='soft_l1',f_scale=max(.001,2*noise),
                     x_scale='jac',max_nfev=55,ftol=3.e-7)
    z=opt.x
    scatter=float(1.4826*np.median(abs(opt.fun-np.median(opt.fun))))
    require(abs(z[2])<.238 and max(abs(z[:2]))<.54,'timing limit')
    require(z[3]>lo[3]+.0005 and z[3]<hi[3]-.0005,'duration limit')
    depth=z[5:7]*overlap(b/z[3],z[4])*(1.-z[7:9]*(b/z[3])**2)
    require(min(depth)>.005 and min(depth)>1.5*scatter,'weak eclipse')
    require(scatter<max(.015,4*noise),'poor geometry')
    orbit=Orbit(p+z[2]*STEP,*(centres+z[:2]*h),b,z[3],z[4])
    require(abs(wrap((orbit.c-orbit.a)/orbit.p-.5))<.035,'secondary offset')
    return orbit,dict(noise=noise,scatter=scatter,depth_a=depth[0],depth_c=depth[1],
                      iterations=opt.nfev,converged=opt.success)
