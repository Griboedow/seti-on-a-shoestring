"""Audit constrained allocations and independently integrate the wrapped decision law."""
import json
import sys
import numpy as np
from evaluate import CHANNELS,report
from dynamics import D,DIFF,HERE,DESIGNS,HALF,SIGMA,drives,wrap,schedule,pin


def independent(mu,sigma):
    # The square wave's Fourier series after Gaussian convolution.
    return .5+(2/np.pi)*sum(np.sin(k*mu)*np.exp(-.5*(k*sigma)**2)/k for k in range(1,63,2))


def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k in y:
            compare(x[k],y[k])
    elif isinstance(y,list):
        for a,b in zip(x,y,strict=True):
            compare(a,b)
    else:
        np.testing.assert_allclose(x,y,atol=2e-10,rtol=1e-10)


def budget(rho):
    weights=np.array([2.,-3.,1.])
    quality=np.ones_like(weights)
    if rho and np.isfinite(rho):
        weights=np.r_[weights,-1.,2.,-1.]
        quality=np.r_[quality,[rho]*3]
    t=np.abs(weights)/quality
    allocation=3*t/t.sum()
    variance=SIGMA**2*np.sum((weights/quality)**2/allocation)
    assert np.isclose(variance,SIGMA**2*t.sum()**2/3)
    return np.sqrt(variance)


def control():
    rng=np.random.default_rng(20259)
    phase=rng.uniform(-np.pi,np.pi,size=(3,2048))
    q=rng.uniform(-np.pi,np.pi,size=2048)
    s=rng.choice([-1,1],size=len(q))
    a,b,u,v,c=rng.normal(size=(5,len(q)))
    angles=[q+a]
    measured=[]
    for j in range(3):
        q=wrap(-2*(q+s*D*(j==1))+c+phase[j])
        angles.append(wrap(q+a+(j+1)*b))
        measured.append(wrap(phase[j]+u+(j+1)*v))
    angles[2][:]=np.nan
    r=2*angles[0]-3*angles[1]+angles[3]
    z=measured[0]-2*measured[1]+measured[2]
    np.testing.assert_allclose(wrap(r-z-4*s*D),0.,atol=4e-14)
    # A phase known only modulo pi is sufficient at the central pump read.
    np.testing.assert_allclose(wrap(r-z+2*np.pi-4*s*D),0.,atol=4e-14)


def checks(b,scores):
    for name in DESIGNS:
        assert scores[name]["refinement"]["error"]<.003
        p=dict(drives())["uniform"]
        q=b[name+"_uniform"]
        for label,rho in CHANNELS.items():
            raw=q[...,0]
            m=raw if rho is None else raw-(p[:,0]-2*p[:,1]+p[:,2])
            success=independent(m*HALF,budget(rho))
            present=np.all(q[...,1:]>=.1,axis=-1)
            np.testing.assert_allclose((success*present).mean(),scores[name]["uniform"][label],atol=1e-10)
    signs,phases=schedule()
    series=b["stream"]
    m=series[...,0]-(phases[:,:,0]-2*phases[:,:,1]+phases[:,:,2])
    expected=independent(m*signs,budget(1.))
    np.testing.assert_allclose(np.mean(expected*(series[...,1:].min(axis=-1)>=.1)),
                               scores["stream"]["overall"]["equal"],atol=1e-10)
    assert scores["stream"]["overall"]["n"]==65536


if __name__=="__main__":
    for key in ("forecast","model","results_lock","figures"):
        pin(key)
    control()
    with np.load(HERE/"measured.npz",allow_pickle=False) as b:
        d=report(b)
        compare(d,json.loads((HERE/"scores.json").read_bytes()))
        checks(b,d)
        if "--cpu" in sys.argv:
            from cpu import audit
            audit(b)
    print("Verified drive phases, work-independent precision budget, sine decisions and stream exposure.")
