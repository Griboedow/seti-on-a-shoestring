"""Independent small enumerations, then the full measured phase sweep."""
import sys
import numpy as np
from limits import BITS, EPS, compare, independent, normalize
import rounding


def direct(p,t,b):
    # Literal shared orientations sampled between successive breakpoints.
    m = 2**b
    u,v = np.angle(p)*m/(2*np.pi),np.angle(t)*m/(2*np.pi)
    w = abs(p)*abs(t)
    base = w.sum(axis=0)
    cuts = sorted((.5-np.r_[u.ravel(),v.ravel()])%1)
    results = []
    for left,right in zip(cuts,cuts[1:]+[cuts[0]+1]):
        if left==right:
            continue
        off = (left+right)/2
        a,c = [np.exp(2j*np.pi*np.floor(z+.5+off)/m) for z in [u,v]]
        s = (a.conj()*c*w).sum(axis=0)
        results.append([s.real.sum()/base.sum(),(s[0]*s[1].conj()).real/np.prod(base)])
    return np.min(results,axis=0),np.max(results,axis=0)


def literal(a,b):
    # No angle sort or convex hull. Every endpoint in both hands is selectable.
    choices = (np.arange(256)[:,None]>>np.arange(8))&1
    out = []
    for x,y in zip(a,b,strict=True):
        u,v = np.where(choices[None],x[:,None],y[:,None]).sum(axis=2)
        prod = (u[:,None]*v[None].conj()).real
        out.append([prod.min(),prod.max()])
    return np.array(out)


def synthetic(device=None):
    rng = np.random.default_rng(85562)
    a = rng.normal(size=(4,100,8,2))
    p,t = a[0]+1j*a[1],a[2]+1j*a[3]
    for b in BITS:
        z = compare(p,t,b,device)
        for i in [0,2,80]:
            lo,hi = direct(p[i],t[i],b)
            np.testing.assert_allclose(z[i,:,3:],np.column_stack([lo,hi]),atol=2.e-13)
        ps,ts,w = normalize(p[:4],t[:4])
        q = np.angle(ps.conj()*ts)*(2**b)/(2*np.pi)
        endpoints = [np.exp(2j*np.pi*fn(q)/(2**b))*w/w.sum(axis=2,keepdims=True)
                     for fn in (np.floor,np.ceil)]
        np.testing.assert_allclose(z[:4,1,1:3],literal(*endpoints),atol=2.e-13)
        # Compare actual rotations which differ from band to band.
        rot = np.exp(2j*np.pi*rng.random(p.shape))
        other = compare(p*rot,t*rot,b)
        np.testing.assert_allclose(z[:,:,:3],other[:,:,:3],rtol=0.,atol=EPS)
        np.testing.assert_allclose(z[:,0,0],compare(p,t,1)[:,0,0])
    # Degenerate zero and collinear segments.
    x = rng.uniform(-1,1,(4,2,8)).astype(complex)/8
    for y in (x,-x,1j*x):
        lo,hi = independent(x,y,np.ones((4,2)),device)
        np.testing.assert_allclose(np.column_stack([lo[:,1],hi[:,1]]),literal(x,y),atol=2.e-13)


def main():
    gpu = None
    if "--gpu" in sys.argv:
        from compute import Exhaustive
        gpu = Exhaustive()
    rounding.plan()
    synthetic(gpu)
    count = gpu.count if gpu is not None else 0
    n = 0
    for part in ("development","confirmation"):
        df,picks = rounding.scan(part,device=gpu)
        assert len(df)==96
        assert (df.shared>=df.guaranteed).all()
        assert (df.best>=df.worst).all()
        assert (df.original<=df.n).all()
        n += int(df.n.sum())//2
    if gpu is not None:
        assert gpu.count-count==n*65536
        print("Measured endpoint combinations on GPU",gpu.count-count)
    print("Checked all phase origins on both samples with widths",picks)


if __name__=="__main__":
    main()
