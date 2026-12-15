"""Acquire a local topocentric phase from a single intensity-only sweep."""
import sys
import numpy as np
from scipy.ndimage import uniform_filter1d
from ranges import HERE, manifest, FIRST, get

P0 = 89397
DM = 67.97
REF = 2316.
K = 4.148808e9


def delay(f):
    return K*DM*(np.asarray(f,dtype=float)**-2-REF**-2)


def intensity(record):
    raw,f,o,s,good = record
    x = (raw[:,:2].astype("f8")-127.5)*s[:2]+o[:2]
    return np.sum(x,axis=1),f,good


def sweep():
    manifest("pilot_ranges",FIRST,True)
    items = [intensity(next(get(*spec,slice(0,320)))) for spec in FIRST]
    data = np.concatenate([a[0] for a in items]).T
    f = items[0][1].astype(float)
    ok = np.logical_and.reduce([item[2] for item in items])
    med = np.median(data,axis=1)
    scale = np.median(abs(data-med[:,None]),axis=1)*1.4826
    ok &= np.isfinite(med)&np.isfinite(scale)&(scale>0)
    out = np.zeros((len(f),3000),np.float32)
    for k in np.flatnonzero(ok):
        y = (data[k]-med[k])/scale[k]
        out[k] = np.mean(y.reshape(-1,32),axis=-1)
    return dict(freq=f,good=ok,y=out)


def fold(s):
    f,y,ok = s["freq"],s["y"],s["good"]
    t = FIRST[0][1]+np.arange(y.shape[1])*32+15.5
    bins = 1400
    for dm in (True,False):
        d = delay(f) if dm else np.zeros(len(f))
        phase = np.floor(((t[None,:]-d[:,None])%P0)*bins/P0).astype(int)
        for low,high in ((1500,4000),(1500,2100),(2100,2500),(2500,3200),(3200,4000),(2250,2370)):
            j = ok&(f>=low)&(f<high)
            idx = phase[j].ravel()
            data = y[j].ravel()
            value = np.bincount(idx,weights=np.clip(data,-2.,20.),minlength=bins)
            count = np.bincount(idx,minlength=bins)
            v = value/np.maximum(count,1)
            smooth = uniform_filter1d(v,5,mode="wrap")
            k = smooth.argmax()
            peak = (k+.5)*P0/bins
            sdev = np.median(abs(smooth-np.median(smooth)))*1.4826
            yield dict(dispersed=dm,lo=low,hi=high,n=j.sum(),phase=peak,max=smooth[k],
                       relative=(smooth[k]-np.median(smooth))/sdev)


if __name__=="__main__":
    path = HERE/"sweep.npz"
    if not path.exists():
        np.savez_compressed(path,**sweep())
    with np.load(path) as f:
        s = dict(f)
    if "--raw" in sys.argv:
        for key,v in sweep().items():
            np.testing.assert_array_equal(s[key],v)
    import pandas as pd
    print(pd.DataFrame(fold(s)).round(4).to_string(index=False))
