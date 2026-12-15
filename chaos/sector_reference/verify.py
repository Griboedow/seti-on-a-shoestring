"""Independent checks for the phase grid, affine ambiguities and paired products."""
from math import gcd
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import angles as a
import study as s


def original():
    old,now = (json.loads((a.HERE/k).read_text()) for k in ("plan_initial.json","plan.json"))
    assert [k for k in old if old[k]!=now[k]]==["angles.py"]
    b = (a.HERE/"angles.py").read_bytes().replace(b"\r\n",b"\n")
    b = b.replace(b"transpose(0,2,1,3)",b"transpose(2,0,1,3)")
    assert hashlib.sha256(b).hexdigest()==old["angles.py"]


def direct(y):
    # Compute phases as unwrapped linear combinations rather than multiplying phasors.
    r = a.scan(y)
    for n,v in enumerate(y):
        for j in range(1,17):
            for i,(l,h) in enumerate(zip(a.DIV,a.DIV[1:])):
                b = j*v[l:h]
                first = np.exp(1j*(2*b[:-1]-b[1:])).mean()
                second = np.exp(1j*(4*b[:-2]-b[2:])).mean()
                width = max(abs(np.exp(1j*q*b).mean()) for q in (1,2,4))
                if i==0:
                    u = np.exp(-1j*np.angle(first))
                ref = [(first*u).real,(second*u**3).real,width]
                np.testing.assert_allclose([r[k][n,i,j-1] for k in ("one","two","width")],
                                           ref,rtol=0.,atol=2.e-11)


def math_checks():
    seq = a.cycle()
    bits = np.stack([np.roll(seq,-j) for j in range(8)]).T
    assert np.unique(bits,axis=0).shape==(256,8)
    d = a.fractions(np.resize(seq,256+51))
    np.testing.assert_allclose(a.wrap(2*d-np.roll(d,-1)),0,atol=5.e-16)
    n = np.arange(a.T)
    for m in a.ORDER:
        k,alpha,noise,u,*_ = a.schedule(m)
        assert np.max(abs(a.wrap(2*u[:,:-1]-u[:,1:])))<1.e-15
        h = a.TAU/m
        b = h/(a.TRAIN-1)
        slope = (alpha[0]+b*n)+h*(k[0]+u[0])
        z = np.exp(1j*m*slope)
        d = z[:-1]**2*z[1:].conj()
        np.testing.assert_allclose(d,np.exp(1j*m*(alpha[0]+b*(n[:-1]-1))),atol=1.e-12)
        assert abs(np.mean(d[:a.TRAIN-1]))<1.e-12
        variants = set()
        for i,j in np.ndindex(m,m):
            new = (k[0]-i-j*n)%m
            variants.add(tuple(new[:2]))
            y = alpha[0]+h*i+(b+h*j)*n+h*(new+u[0])
            np.testing.assert_allclose(np.exp(1j*(y-slope)),1,atol=7.e-12)
            np.testing.assert_array_equal(np.diff(new-k[0],n=2)%m,0)
        assert len(variants)==m*m
        for distance in range(1,m+2):
            assert sum(j*distance%m==0 for j in range(m))==gcd(distance,m)
        state = (k+u)/m
        q = (k[:,1:]-2*k[:,:-1]-np.floor(2*u[:,:-1]))%m
        np.testing.assert_allclose(a.wrap(state[:,1:]-2*state[:,:-1]-q/m),0,atol=1.e-15)
        direct((alpha[:,None]+h*(k+u)+.05*noise)[:2])
        for precision in range(1,25):
            x = np.arange(1,11)/2.**precision
            for _ in range(precision):
                x = 2*x%1.
            assert np.all(x==0)


def summaries():
    s.plan()
    original()
    s.lock()
    math_checks()
    df = pd.read_csv(a.HERE/"models.csv")
    v = pd.read_csv(a.HERE/"uncertainty.csv")
    assert len(v)==9 and np.all(abs(v.ratio-1)<.1)
    for r in v.itertuples():
        expected = a.variance(r.m,np.deg2rad(r.deg),a.TRAIN-1)
        np.testing.assert_allclose(expected,r.theory)
        np.testing.assert_allclose(r.observed/r.theory,r.ratio)
    assert len(df)==len(df.drop_duplicates(["m","mode","deg"]))==108
    assert not df[df["mode"].isin(["independent","center","pairs"])].any_order.any()
    for m in a.ORDER:
        name,y,k,alpha,z = next(a.sources(m))
        sample = dict(m=m,mode=name,deg=3,n=a.N,**s.statistics(y+np.deg2rad(3)*z,k,alpha,m))
        sub = df[(df.m==m)&(df.deg==3)&(df["mode"]==name)]
        pd.testing.assert_frame_equal(pd.DataFrame([sample]),sub.reset_index(drop=True),
                                      check_dtype=False,check_exact=False,atol=1.e-10,rtol=1.e-10)
    r = pd.read_csv(a.HERE/"replays.csv")
    assert len(r)==len(r.drop_duplicates(["layout","surface","offset","mode"]))==108
    assert not pd.read_csv(a.HERE/"data.csv").live.any()
    assert ((df.exact<=df.selected)&(df.combined<=df.exact)).all()


if __name__=="__main__":
    summaries()
    if "--all" in sys.argv or "--raw" in sys.argv:
        s.run(raw="--raw" in sys.argv)
    print("Verified order search, affine equivalences, simulation checks and reported counts.")
