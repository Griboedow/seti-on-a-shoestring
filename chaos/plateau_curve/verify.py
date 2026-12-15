"""Audit polynomial clock fits against full dummy-variable regression."""
import json
import sys
import numpy as np
from curve import N,HERE,WINDOWS,design,report,pin,study,lift
from ranges import verify_ranges,load_raw


def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k in y:
            compare(x[k],y[k])
    elif isinstance(y,(bool,int)):
        assert x==y
    else:
        np.testing.assert_allclose(x,y,atol=2e-8,rtol=2e-8)


def alternative(y,order,transfer):
    # Simultaneously fit one constant per level and a global clock, with no offset column.
    t=np.delete(np.arange(4*N),np.arange(2,4*N,4))
    indices=np.searchsorted(np.arange(N)*4,t,side="left")
    x=np.array([((t-2*N)/(2*N))**j for j in range(1,order+1)]).T
    right=2*N if transfer else 4*N
    mask=t<right
    levels=np.eye(N+1)[indices]
    full=np.column_stack([levels[:,:indices[mask].max()+1],x])
    coeff=np.linalg.lstsq(full[mask],y[mask],rcond=None)[0]
    residual=y-x@coeff[-order:]
    vals=levels.T@residual/levels.sum(axis=0)
    return np.diff(vals[N//2+1:] if transfer else vals)


def audit():
    rng=np.random.default_rng(823)
    y=rng.normal(size=3*N)
    for transfer in (False,True):
        prev=None
        for degree in (1,2,3):
            weights,b,x,lookup,means=design(degree,transfer)
            np.testing.assert_allclose(weights@y,alternative(y,degree,transfer),atol=2e-10)
            # A pure clock must vanish and all signed steps must be preserved.
            start=1+N//2 if transfer else 0
            exact=np.diff(np.eye(N+1),axis=0)[start:]
            np.testing.assert_allclose(weights@lookup,exact,atol=1e-12)
            np.testing.assert_allclose(weights@x,0.,atol=1e-12)
            if transfer:
                assert np.all(b[:,3*N//2:]==0)
                assert weights.shape==(63,384)
                # With the clock coefficients frozen, an offset on all future groups cancels.
                np.testing.assert_allclose(weights[:,3*N//2:].sum(axis=1),0.,atol=1e-12)
            else:
                norms=np.sum(weights**2,axis=-1)
                if prev is not None:
                    assert (norms>=prev-1e-11).all()
                prev=norms
    noise=rng.normal(size=(2,N,4))
    truth=lift(noise)
    noise[...,2]=np.nan
    np.testing.assert_array_equal(lift(noise),truth)


def measurement(name,d):
    with np.load(HERE/(name+".npz"),allow_pickle=False) as b:
        q=np.angle(study.packet(b["clean"],250,5)).reshape(2,-1,N,4)
        signal=lift(q)
        for k in (1,2):
            for transfer in (False,True):
                row=d[name]["250"][str(k)]
                if transfer:
                    row=row["transfer"]
                weights=design(k,transfer)[0]
                estimates=signal@weights.T
                both=sum(int((s*estimates+np.pi/32>0).all(axis=0).sum()) for s in (-1,1))
                # Both sign choices at each location. A failure would flag dependence on other steps.
                assert row["both"]==16*both
                for a in range(2):
                    np.testing.assert_allclose(estimates[a,-1],alternative(signal[a,-1],k,transfer),atol=2e-10)


if __name__=="__main__":
    pin("figures")
    pin("results_lock")
    verify_ranges()
    audit()
    data=report()
    compare(data,json.loads((HERE/"scores.json").read_bytes()))
    for name in WINDOWS:
        measurement(name,data)
    if "--raw" in sys.argv:
        load_raw(False)
    print("Verified plateau elimination, curvature, withheld halves and 2,052 record references.")
