"""Audit Gaussian bounds, state pairing and the rank of the passive estimator."""
from fractions import Fraction as F
import json
import math
import numpy as np
from trains import BITS,D,HERE,LENGTHS,limit,local,pin,pooled,report,theory,transmit,wrap


def gaussian_integral(q):
    # Bound integral_0^sqrt(q) exp(-t^2/2) dt without floating point or pi.
    assert 0<q<=6
    scale=10**30
    r=math.isqrt(q.numerator*scale**2//q.denominator)
    lo,hi=F(r,scale),F(r+1,scale)
    assert lo**2<=q<hi**2
    v=F(0)
    for j in range(41):
        v+=(-q/2)**j/(math.factorial(j)*(2*j+1))
        if j==39:
            lower=v*lo
    assert 0<lower<v*hi
    return lower,v*hi


def crossing():
    upper=gaussian_integral(F(448,85))
    for n in range(2,49):
        t=F(14,3)*(n-1)+2
        # Derive from the independent plateau sizes and observation times.
        means=[F(0)]+[4*k+F(8,3) for k in range(n-1)]+[F(4*n-2)]
        sizes=[1]+[3]*(n-1)+[2]
        bounds=[]
        for j in {0,1,n-1}:
            v=F(1,sizes[j])+F(1,sizes[j+1])+(means[j+1]-means[j])**2/t
            bounds.append((n-2 if 0<j<n-1 else 1,gaussian_integral(4/v)))
        scores=[sum(k*b[i] for k,b in bounds)/n for i in range(2)]
        if n<48:
            assert scores[1]<upper[0]
        else:
            # Even division by 3 (>sqrt(2*pi)) leaves a margin above 1e-5.
            assert scores[0]-upper[1]>F(3,10**5)
    assert 6*4096*.5*math.erfc(9/math.sqrt(2))<1e-14


def pairing():
    assert (1+F(1,4)+F(1,16))/(1-F(1,256))==F(112,85)
    # Exact turn arithmetic also tests a displacement too small for binary64 at the start.
    for k in (0,1,7,48,128):
        t=4*k+1
        d=F(1,64)
        x=F(7,31)
        y=(x+2*d/F((-2)**t))%1
        distance=F(0)
        for j in range(t+27):
            diff=(y-x+F(1,2))%1-F(1,2)
            if j<=t:
                assert diff==2*d/F((-2)**(t-j))
                if j%4!=2:
                    distance+=(diff/(2*d))**2
            else:
                assert diff==0
            kick=d if j%4==1 else 0
            x=(-2*(x+kick)+F(3,29))%1
            y=(-2*(y+(-kick if j==t else kick))+F(3,29))%1
        assert F(5,4)<=distance<F(112,85)


def direct():
    rng=np.random.default_rng(133)
    for n in (1,2,7,48,256):
        s=2*rng.integers(2,size=(21,n))-1
        x,c=rng.uniform(-np.pi,np.pi,(2,len(s)))
        p,d=transmit(x,c,s)
        tick=np.arange(4*n).reshape(n,4)
        for drift in (-np.pi,-1.,0.,.21,3.1414):
            q=wrap(p+drift*tick+.3)
            a=wrap(d+drift*tick+.3)
            q[...,2]=a[...,2]=np.nan
            np.testing.assert_allclose(pooled(q),D*s,atol=2e-10)
            assert np.all(local(a,1)*s>0)
        if n>48:
            continue
        ticks=tick[:,[0,1,3]].ravel()
        design=np.column_stack([np.ones(ticks.size),ticks]+[(ticks>4*j).astype(float) for j in range(n)])
        # Direct unconstrained least squares, fitting each unknown step separately.
        inverse=np.linalg.pinv(design)[2:]
        perturb=rng.uniform(-.449,.449,p.shape)
        z=p+perturb+3.139*tick
        u=wrap(z)
        u[...,2]=np.nan
        fitted=z[...,[0,1,3]].reshape(len(s),-1)@inverse.T
        np.testing.assert_allclose(pooled(u),fitted,atol=2e-10)
        values=[.5*math.erfc(-math.sqrt(2)/np.linalg.norm(r)) for r in inverse]
        assert abs(np.mean(values)-theory(n)["mean"])<1e-11


def check():
    for k in ("design","model","results_lock","figures"):
        pin(k)
    pairing()
    crossing()
    direct()
    d=report()
    ref=json.loads((HERE/"scores.json").read_bytes())
    for k in ("trains","broken"):
        for a,b in zip(d[k] if k=="trains" else [d[k]],ref[k] if k=="trains" else [ref[k]],strict=True):
            for field in ("n","bits","trains","passive","pooled","doubler","independent_clocks"):
                assert a[field]==b[field]
    assert d["first_certified"]==48 and d["higher_also_certified"]
    assert abs(d["doubler_upper"]-ref["doubler_upper"])<1e-14
    assert limit()<.99<theory(256)["guarantee"]
    for n,r in zip(LENGTHS,d["trains"],strict=True):
        assert abs(r["pooled"]/BITS-theory(n)["mean"])<.004
        assert abs(r["doubler"]/BITS-d["doubler_local"])<.004
        assert abs(r["passive"]/BITS-theory(1)["mean"])<.004
    print("Verified exact state pairing, Gaussian brackets, wrapped least squares and 2,621,440 signs.")


if __name__=="__main__":
    check()
