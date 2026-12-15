"""Fit one early clock and preserve the original unsigned intensities near each pulse."""
import hashlib
import json

import numpy as np
import pandas as pd

from power import HERE, SCR, BLOCK, NROWS, NROW, pin, save

SIDE = np.arange(-192,193)
STEP = 64
P0 = 253065.
SIZE = int(800*P0/(STEP*8))
NTEST = 3900
SEAM = BLOCK*NROW[0]


def clock(y,mean):
    # The first averaged bin is centered at unaveraged sample 3.5.
    power = y[:8*SIZE].reshape(SIZE,8,2).mean(axis=1).sum(axis=1)
    power -= mean[np.arange(SIZE)//(BLOCK//8)].sum(axis=1)
    t = (np.arange(SIZE)*8+3.5)*STEP
    rows = []
    for period in P0+.25*np.arange(-160,161):
        ix = (t*(512./period)).astype(np.int64)%512
        f = np.bincount(ix,weights=power,minlength=512)/np.bincount(ix,minlength=512)
        v = sum(np.roll(f,j) for j in range(-2,3))/5.
        j = int(np.argmax(v))
        rows.append(dict(period_us=period,bin=j,strength=v[j]))
    return pd.DataFrame(rows)


def centers(curve):
    best = curve.iloc[int(curve.strength.argmax())]
    p = float(best.period_us)/STEP
    k = (best["bin"]+.5)/512.
    c = np.rint((np.arange(5000)+k)*p).astype(int)
    return c[(c>=1250) & (c<BLOCK*NROWS-1250)]


def collect(y,mean,c):
    i = c[:,None]+SIDE
    offsum = y[i-768].sum(axis=1)+y[i+768].sum(axis=1)
    return dict(mean=mean,centers=c,on=y[i],offsum=offsum.astype(np.uint32),control=y[i+500])


def inputs(y,create=False):
    pin()
    assert y.dtype==np.uint16 and y.shape==(NROWS*BLOCK,2)
    meta = dict(sha256=hashlib.sha256(y.tobytes()).hexdigest(),samples=len(y),seam=SEAM)
    path = HERE/"sums.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(meta,indent=2,sort_keys=True)+"\n").encode())
    assert meta == json.loads(path.read_text())
    mean = y.reshape(-1,BLOCK,2).mean(axis=1)
    curve = save("period",clock(y,mean),create)
    data = collect(y,mean,centers(curve))
    f = HERE/"gates.npz"
    if create and not f.exists():
        np.savez_compressed(f,**data)
    with np.load(f) as z:
        for name,value in data.items():
            np.testing.assert_array_equal(value,z[name])
    return data


def cached():
    pin()
    with np.load(HERE/"gates.npz") as z:
        data = dict(z)
    np.testing.assert_array_equal(centers(pd.read_csv(HERE/"period.csv")),data["centers"])
    return data


def samples(data):
    c,m = data["centers"],data["mean"]
    i = c[:,None]+SIDE
    total = data["offsum"]-m[(i-768)//BLOCK].sum(axis=1)-m[(i+768)//BLOCK].sum(axis=1)
    base = total/(2*len(SIDE))
    return (data["on"]-m[i//BLOCK]-base[:,None,:],
            data["control"]-m[(i+500)//BLOCK]-base[:,None,:])


def amplitudes(data,create=False):
    a,b = samples(data)
    template = a[:800].mean(axis=0).sum(axis=1)
    w = np.maximum(0.,np.convolve(template,np.ones(9)/9.,"same"))
    w /= np.linalg.norm(w)
    save("template",pd.DataFrame(dict(bin=SIDE,profile=template,weight=w)),create)
    return np.einsum("ntc,t->nc",a,w),np.einsum("ntc,t->nc",b,w)


if __name__=="__main__":
    data = inputs(np.load(SCR/"sums.npy"),True)
    curve = pd.read_csv(HERE/"period.csv")
    print(curve.iloc[curve.strength.argmax()])
    print("Gates",len(data["centers"]))
    amplitudes(data,True)
