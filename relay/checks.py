"""Deterministic checks on cancellation, missing data and the rotation statistic."""
from model import *

def check():
    rng=np.random.default_rng(20261215)
    for n in [703,720]:
        t=np.arange(n)*CADENCE
        p=53*CADENCE;q=71*CADENCE
        f=np.sin(2*np.pi*t/p)+np.cos(8*np.pi*t/q)+.02*t
        f[310:319]=np.nan
        c,num=corners(t,f,p,q)
        d=c[0]-c[1]-c[2]+c[3]
        assert np.nanmax(abs(d))<1.e-10
        assert np.isnan(d[315]) and num[315]==0
        # A pulse unique to the joint state survives in D at its own time.
        f[200]+=3.
        c,num=corners(t,f,p,q)
        d=c[0]-c[1]-c[2]+c[3]
        assert abs(d[200]-3.)<1.e-10
        f+=rng.normal(0,.1,n)
        c,num=corners(t,f,1.128,1.893)
        d=c[0]-c[1]-c[2]+c[3]
        w=rng.integers(10,size=n)/9
        rot=rng.integers(n,size=80)
        score,den,_,_=matched(w,c,rot)
        for k,r in enumerate(rot):
            u=np.roll(w,r)
            assert abs(np.nansum(u*d)-score[k])<1.e-9
            assert abs(np.sum(u[np.isfinite(d)]**2)-den[k])<1.e-9
        out=shifted(t,f,.5*CADENCE)
        assert np.isnan(out[309:319]).all() and np.isnan(out[-1])
    # Both centers are outside the star. The front planet determines the direction.
    x=np.full((2,9),3.)
    y=np.zeros_like(x)
    a=(x,y,y,x>0)
    b=(x+.1,y,y+10.,x>0)
    assert np.all(visible(a,b,.05)==1) and np.all(visible(b,a,.05)==0)
    assert np.all(visible(a,b,.2)==0) and np.all(visible(a,b,.05,.1)==0)
    print("Cancellation, pulses, interpolation, 160 rotations and visibility passed.")

if __name__=="__main__":check()
