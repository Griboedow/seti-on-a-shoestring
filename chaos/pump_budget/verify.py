"""Audit the work accounting and decisions without a GPU or a voltage archive."""
import itertools
import json
import sys
import numpy as np
from scipy.special import ndtr
from engine import HERE, pin, DESIGNS
from score import report, majority


def same(x,y):
    if isinstance(y,dict):
        assert x.keys() == y.keys()
        for k in y:
            same(x[k],y[k])
    else:
        np.testing.assert_allclose(x,y,atol=5e-11,rtol=5e-11)


def audit_votes():
    rng = np.random.default_rng(9071)
    draws = rng.dirichlet([1.,.25,1.],size=(8,5))
    p = np.zeros(5)
    for choices in itertools.product(range(3),repeat=8):
        s = sum(choices)-8
        if s>=0:
            p += np.prod(draws[np.arange(8),:,choices],axis=0)*(.5 if not s else 1.)
    np.testing.assert_allclose(majority(draws)[:,2],p,atol=1e-12)


def check(b,d):
    bits = 2*np.random.default_rng(70372).integers(2,size=(16,1024))-1
    for name in DESIGNS:
        q = d[name]["send"]
        a = b[name+"_send_response"]
        theta = a[...,0]*bits
        # The nearest two sign boundaries suffice on [-pi,pi] at this sigma.
        sd = np.pi/64*np.sqrt(14.)
        p = ndtr(theta/sd)-ndtr((theta-np.pi)/sd)+ndtr((-np.pi-theta)/sd)
        visible = np.min(a[...,1:],axis=-1) >= .1
        score = sum(float((p*visible)[bits==k].mean()) for k in (1,-1))*.5
        row = np.array(q["channel"]["rows"])
        def h(y):
            y = y[y>0]
            return -np.dot(y,np.log2(y))
        info = h(row.mean(axis=0))-.5*sum(map(h,row))
        np.testing.assert_allclose([score,info],[q["channel"]["correct"],
                                                q["channel"]["information"]],atol=1e-12)
        z = b[name+"_test_start"]
        s = b[name+"_test_sign"]
        for prefix in ("","fine_"):
            v = b[name+"_test_"+prefix+"work"]
            ratio = 1+s*.995/(256*DESIGNS[name][0])
            delta = s*.995*np.pi/32
            xb = z[:,0]*np.cos(delta)+z[:,1]*np.sin(delta)/ratio
            w1,w2 = (ratio**2-1)*np.stack((z[:,0]**2,-xb**2))
            np.testing.assert_allclose(v[:,2],w1+w2,atol=1e-12)
            np.testing.assert_allclose(v[:,3],w1.clip(0)+w2.clip(0),atol=1e-12)
            np.testing.assert_allclose(v[:,15]-v[:,12],v[:,11],atol=1e-11)
            assert np.max(abs(v[:,13:15])/np.maximum(1.,np.maximum(v[:,12],v[:,1]))[:,None]) < 1e-4


if __name__ == "__main__":
    for key in ("forecast","model","result_lock","figures"):
        pin(key)
    audit_votes()
    with np.load(HERE/"integrals.npz",allow_pickle=False) as b:
        d=report(b)
        same(d,json.loads((HERE/"summary.json").read_bytes()))
        check(b,d)
    if "--cpu" in sys.argv:
        from independent import check as integrate
        integrate()
    print("Validated work, losses, sign probabilities, repeated votes and rate comparisons.")
