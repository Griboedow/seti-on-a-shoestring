"""Inverse control intervals and synthetic analog phases for the sign reader."""
from itertools import product
import numpy as np

HALF = np.pi/2
GENERATORS = ("map","independent","binary","one_step","timer")


def inverse(signs,endpoint=.5):
    u = np.asarray(endpoint,dtype=float)
    for sign in np.asarray(signs).T[::-1]:
        u = np.where(sign>0,1.-u/2,u/2)
    return u


def trajectory(u,n):
    y = np.asarray(u,dtype=float)
    out = []
    for _ in range(n):
        out.append(-np.cos(np.pi*y))
        y = 2*np.minimum(y,1-y)
    return np.stack(out,axis=-1)


def initial_control(n):
    w = np.ldexp(1.,-n)
    return dict(bits=n,probability=w,u_margin=.5*w,
                smallest_deg=90*np.sin(.5*np.pi*w)**2,
                largest_deg=45*np.sin(np.pi*w))


def check_partition(n):
    v = np.arange(2**n,dtype=np.int64)
    words = np.where((v[:,None]>>np.arange(n))&1,1,-1)
    lo,hi = np.sort(np.array([inverse(words,end) for end in (0.,1.)]),axis=0)
    np.testing.assert_array_equal(np.sort(lo),v/(2**n))
    np.testing.assert_array_equal(hi-lo,np.full(len(v),2.**-n))
    u = inverse(words)
    states = trajectory(u,n)
    np.testing.assert_array_equal(np.sign(states),words)
    np.testing.assert_allclose(states[:,1:],1.-2*states[:,:-1]**2,atol=2.e-15)
    widths = 45*(np.cos(np.pi*lo)-np.cos(np.pi*hi))
    target = initial_control(n)
    np.testing.assert_allclose([widths.min(),widths.max()],
                               [target["smallest_deg"],target["largest_deg"]],atol=1.e-12)


def signals(stage,seed,n):
    rng = np.random.default_rng([78124,stage,seed])
    u = rng.uniform(.0,1.,size=n)
    state = trajectory(u,32)
    # Independent magnitudes conditional only on the next sign.
    labels = rng.choice([-1,1],size=(n,33))
    r = .5*(rng.random((n,32))+(labels[:,1:]<0))
    surrogate = labels[:,:-1]*np.sin(HALF*r)
    independent = -np.cos(np.pi*rng.random((n,32)))
    timer = np.broadcast_to(np.where(np.arange(32)%2,1,-1),state.shape)
    return {k:x*HALF for k,x in zip(GENERATORS,(state,independent,np.sign(state),surrogate,timer))}


def predict(phi,steps):
    x = np.clip(phi/HALF,-1.,1.)
    for _ in range(steps):
        x = 1.-2*x*x
    return x>0
