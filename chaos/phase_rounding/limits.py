"""Sharp phase-origin bounds from the hull of the eight phasor segments in each hand."""
from functools import lru_cache

import numpy as np

BITS = range(1,13)
EPS = 1.e-12
METHODS = ("sum","opposite")


@lru_cache(maxsize=None)
def circle(n):
    k = np.arange(n)
    z = np.exp(2j*np.pi*k/n)
    z[0],z[n//2] = 1.,-1.
    if n>=4:
        z[n//4],z[3*n//4] = 1j,-1j
    return z


def dot(z,t):
    return z.real*t.real+z.imag*t.imag


def normalize(p,t):
    # Axes event, hand, frequency. Scale common and cross-hand scores separately.
    a,b = p.transpose(0,2,1),t.transpose(0,2,1)
    w = abs(a)*abs(b)
    assert np.all(w>0) and np.isfinite(w).all()
    return a,b,w


def scores(z,scale):
    # z and scale end with hand, frequency and hand respectively.
    h = z.sum(axis=-1)
    plain = h.real.sum(axis=-1)/scale.sum(axis=-1)
    cross = dot(h[...,0],h[...,1])/scale.prod(axis=-1)
    return np.stack([plain,cross],axis=-1)


def hull(a,b):
    # Translate each segment to point into the upper half plane. Walk the two
    # chains in ordered directions. Collinear steps need not be discarded.
    d = b-a
    flip = (d.imag<0)|((d.imag==0)&(d.real<0))
    origin = np.where(flip,b,a).sum(axis=-1)
    step = np.where(flip,-d,d)
    order = np.argsort(np.angle(step),axis=-1)
    seq = np.take_along_axis(step,order,axis=-1)
    walk = np.concatenate([seq,-seq],axis=-1)
    return origin[...,None]+walk.cumsum(axis=-1)


def independent(lo,hi,scale,device=None):
    total = scale.sum(axis=-1)
    lower = np.minimum(lo.real,hi.real).sum(axis=(1,2))/total
    upper = np.maximum(lo.real,hi.real).sum(axis=(1,2))/total
    a,b = lo/scale[...,None],hi/scale[...,None]
    vertices = hull(a,b)
    values = dot(vertices[:,0,:,None],vertices[:,1,None,:])
    under,over = values.min(axis=(1,2)),values.max(axis=(1,2))
    if device is not None:
        exhaustive = device(a,b)
        np.testing.assert_allclose(np.column_stack([under,over]),exhaustive,
                                   rtol=0.,atol=2.e-13)
        np.testing.assert_array_equal(classify(exhaustive),classify(np.column_stack([under,over])))
    return np.column_stack([lower,under]),np.column_stack([upper,over])


def shared(x,y,w,n):
    # All 32 phase quantizers advance by one level per sector of shared offset.
    events = np.concatenate([x,y],axis=-1).reshape(len(x),-1)
    edges = np.sort((.5-events)%1,axis=-1)
    widths = np.diff(np.column_stack([edges,1+edges[:,0]]),axis=-1)
    assert np.all((widths==0)|(widths>=1.e-11)), "Check near-coincident angles in higher precision"
    angle = (edges+.5*widths)[:,:,None,None]
    idx = np.floor(y[:,None]+.5+angle)-np.floor(x[:,None]+.5+angle)
    z = w[:,None]*circle(n)[idx.astype(int)%n]
    q = scores(z,w.sum(axis=-1)[:,None])
    return np.min(q,axis=1),np.max(q,axis=1)


def classify(x):
    return np.where(abs(x)<=EPS,0,np.sign(x)).astype(np.int8)


def compare(p,t,bits,device=None):
    n = 2**bits
    a,b,w = normalize(p,t)
    scale = w.sum(axis=-1)
    ideal = scores(a.conj()*b,scale)
    u,v = np.angle(a)*(n/(2*np.pi)),np.angle(b)*(n/(2*np.pi))
    d = v-u
    assert (abs(d-np.rint(d))>=1.e-11).all(), "Check near-integral differences in higher precision"
    lo = w*circle(n)[np.floor(d).astype(int)%n]
    hi = w*circle(n)[np.ceil(d).astype(int)%n]
    low,high = independent(lo,hi,scale,device)
    common_low,common_high = shared(u,v,w,n)
    assert (ideal[:,0]>=low[:,0]-EPS).all() and (ideal[:,0]<=high[:,0]+EPS).all()
    assert (common_low>=low-EPS).all() and (common_high<=high+EPS).all()
    q = np.stack([ideal,low,high,common_low,common_high],axis=-1)
    assert np.max(abs(q))<1.+EPS
    return q


def summarize(q):
    base,lo,hi,a,b = classify(q).T
    expected = (base>0).sum()+.5*(base==0).sum()
    def stable(u,v):
        return ((base==u)&(base==v)&(base!=0)).sum()
    return dict(n=len(q),original=expected,guaranteed=stable(lo,hi),shared=stable(a,b),
                worst=(lo>0).sum()+.5*(lo==0).sum(),best=(hi>0).sum()+.5*(hi==0).sum(),
                zero_low=(lo==0).sum(),zero_high=(hi==0).sum(),
                fraction=stable(lo,hi)/len(q),common_fraction=stable(a,b)/len(q))
