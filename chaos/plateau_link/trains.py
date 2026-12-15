"""Compare identical incomplete phase reads on a common affine clock."""
from pathlib import Path
import math
import hashlib
import json
import numpy as np

HERE=Path(__file__).resolve().parent
D=math.pi/32
SIGMA=D/2
LENGTHS=tuple(2**j for j in range(9))
BITS=2**18


def pin(name):
    for k,h in json.loads((HERE/(name+".json")).read_bytes()).items():
        b=(HERE/k).read_bytes()
        if not k.endswith((".npz",".png")):
            b=b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==h,k


def cdf(x):
    return .5*math.erfc(-x/math.sqrt(2))


def limit():
    return cdf(D/SIGMA*math.sqrt(112/85))


def theory(n):
    assert n>=1
    if n==1:
        first=last=cdf(2*D/(SIGMA*math.sqrt(14)))
        middle=None
        average=first
    else:
        s=14*(n-1)/3+2
        first=cdf(D/SIGMA/math.sqrt(1+1/3+64/(9*s)))
        middle=cdf(D/SIGMA/math.sqrt(2/3+16/s))
        last=cdf(D/SIGMA/math.sqrt(1/3+1/2+100/(9*s)))
        average=(first+last+(n-2)*middle)/n
        if n==2:
            middle=None
    lost=6*n*cdf(-.45/SIGMA)
    return dict(first=first,interior=middle,last=last,mean=average,
                wrap_penalty=lost,guarantee=average-lost)


def wrap(x):
    return (x+np.pi)%(2*np.pi)-np.pi


def reads(q):
    assert q.shape[-1]==4
    a=q[...,[0,1,3]]
    assert np.isfinite(a).all()
    return a


def pooled(q):
    """Last two axes are packet and slot. The output is a signed step estimate."""
    n=q.shape[-2]
    a=reads(q)
    flat=a.reshape(*a.shape[:-2],3*n)
    # A noisy slope estimate, allowed to contain one kick, only sets the winding.
    rough=wrap(flat[...,1:2]-flat[...,:1])
    ticks=(4*np.arange(n)[:,None]+[0,1,3]).ravel()
    delta=wrap(np.diff(flat,axis=-1)-rough*np.diff(ticks))
    y=np.concatenate((np.zeros_like(rough),np.cumsum(delta,axis=-1)),axis=-1)
    groups=y[...,1:-2].reshape(*a.shape[:-2],n-1,3)
    # Within each full group, the observation times relative to the first are 0,2,3.
    num=(groups@np.array([-5.,1.,4.])/3).sum(axis=-1)+(y[...,-1]-y[...,-2])
    slope=num/(14*(n-1)/3+2)
    mid=np.concatenate((y[...,:1],groups.mean(axis=-1),y[...,-2:].mean(axis=-1,keepdims=True)),axis=-1)
    means=np.r_[0.,4*np.arange(n-1)+8/3,4*n-2]
    return np.diff(mid,axis=-1)-np.diff(means)*slope[...,None]


def local(q,polarity):
    return polarity*np.sin(reads(q)@np.array([2.,-3.,1.]))


def transmit(x,c,signs):
    n=signs.shape[-1]
    rotated=x[...,None,None]+D*(np.cumsum(signs,axis=-1)[...,None]-signs[...,None]*np.array([1,0,0,0]))
    doubled=np.empty_like(rotated)
    for k in range(n):
        for j in range(4):
            doubled[...,k,j]=x
            x=wrap(-2*(x+(D*signs[...,k] if j==1 else 0))+c)
    return rotated,doubled


def simulate(n,reset=False):
    rng=np.random.default_rng([261212 if reset else 261211,n])
    count=BITS//n
    x,c=rng.uniform(-np.pi,np.pi,(2,count))
    size=n if reset else 1
    a,b=rng.uniform(-np.pi,np.pi,(2,count,size,1))
    tick=np.arange(4) if reset else np.arange(4*n).reshape(n,4)
    signs=2*rng.integers(2,size=(count,n))-1
    noise=rng.normal(size=(count,n,4))*SIGMA
    additive=a+b*tick+noise
    additive[...,2]=np.nan
    p,d=transmit(x,c,signs)
    p=wrap(p+additive)
    d=wrap(d+additive)
    def count_correct(stat):
        return int((stat*signs>0).sum())
    return dict(n=n,independent_clocks=reset,trains=count,bits=BITS,
                passive=count_correct(local(p,-1)),pooled=count_correct(pooled(p)),
                doubler=count_correct(local(d,1)))


def report():
    table=[dict(**simulate(n),prediction=theory(n)) for n in LENGTHS]
    valid=[n for n in range(1,4097) if theory(n)["guarantee"]>limit()]
    k=min(valid) if valid else None
    return dict(doubler_upper=limit(),doubler_local=cdf(4*D/SIGMA/math.sqrt(14)),
                first_certified=k,higher_also_certified=(valid==list(range(k,4097))) if k else None,
                preceding=theory(k-1) if k else None,threshold=theory(k) if k else None,
                interior_limit=cdf(D/SIGMA*math.sqrt(1.5)),trains=table,broken=simulate(64,True))


if __name__=="__main__":
    pin("design")
    pin("model")
    results=report()
    dst=HERE/"scores.json"
    if not dst.exists():
        dst.write_bytes((json.dumps(results,indent=2,allow_nan=False)+"\n").encode())
    print({k:v for k,v in results.items() if k!="trains"})
    for r in results["trains"]:
        print(r["n"],r["prediction"]["mean"],*[round(r[k]/BITS,6) for k in ("passive","pooled","doubler")])
