"""Differential signs from two Gram matrices per frequency and event pair."""
from functools import lru_cache
import itertools
from math import comb
import numpy as np


def gram(x):
    # Input shape is (event, window, band, hand, sample).
    # Output is (window, band, first event, second event, first hand, second hand).
    return np.einsum("iwbrk,jwbtk->wbijrt",x,x.conj(),optimize=False)


def weight(g,k=1,mult=None,trace=False):
    a,b = g[0],g[k]
    if mult is not None:
        # Keep each band's two hands explicit to test incomplete phase changes.
        z = mult.transpose(1,0,2)
        b = b*z[:,:,None,:,None]*z[:,None,:,None,:].conj()
    if trace:
        return (a.trace(axis1=-2,axis2=-1).conj()*b.trace(axis1=-2,axis2=-1)).real
    return (a.conj()*b).real.sum(axis=(-2,-1))


@lru_cache(maxsize=6)
def patterns(n):
    v = np.array(list(itertools.product((-1,1),repeat=n-1)))
    return np.column_stack((np.ones(len(v),int),v))


def read(d):
    # The objective uses only the strict upper triangle. Never use self-powers.
    a,b = np.triu_indices(len(d),1)
    p = patterns(len(d))
    scores = (p[:,a]*p[:,b])@d[a,b]
    winner = p[np.argmax(scores)]
    return np.where(np.diag(d,1)>0,1,-1),winner[1:]*winner[:-1]


def out(g):
    n = g.shape[2]
    record = {}
    for key,k in (("near",1),("blank",2)):
        d = weight(g,k)
        record[key+"_simple"],record[key+"_joint"] = read(d.sum(axis=0))
        for band in range(2):
            record[key+str(band)] = read(d[band])[1]
        record[key+"_trace"] = read(weight(g,k,trace=True).sum(axis=0))[1]
    assert all(v.shape==(n-1,) for v in record.values())
    return record


def simulate(g,key,natural):
    n = g.shape[2]
    rng = np.random.default_rng(key)
    random = rng.choice([-1,1],size=n)
    state = np.cos(rng.uniform(0,np.pi))
    signs = []
    for _ in range(n):
        state = 1.-2.*state*state
        signs.append(1 if state>=0 else -1)
    z = np.ones((n,2,2),complex)
    one_band,one_hand = z.copy(),z.copy()
    one_band[:,0,:] *= random[:,None]
    one_hand[:,:,0] *= random[:,None]
    flip = z*random[:,None,None]
    mapped = z*np.array(signs)[:,None,None]
    rotations = z*np.exp(2j*np.pi*rng.random(n))[:,None,None]
    out = {}
    for label,m,word in (("random",flip,random),("map",mapped,np.array(signs)),
                         ("band",one_band,random),("hand",one_hand,random),
                         ("phase",rotations,np.ones(n,int))):
        truth = word[1:]*word[:-1]
        choices = read(weight(g,mult=m).sum(axis=0))
        for method,value in zip(("simple","joint"),choices):
            recovered = value*truth
            if label in ("random","map"):
                np.testing.assert_array_equal(recovered,natural["near_"+method])
            out[label+"_"+method] = recovered
    return out


def agreement_distribution(x,y):
    n = len(x)
    a,b = int(np.sum(x>0)),int(np.sum(y>0))
    prob = np.zeros(n+1)
    for k in range(max(a+b-n,0),min(a,b)+1):
        prob[n-a-b+2*k] = comb(a,k)*comb(n-a,b-k)/comb(n,b)
    return prob
