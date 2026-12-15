"""Locate intensity peaks in the NRT arrays. No polarization selection."""
from pathlib import Path
import hashlib
import io
import json
import tarfile
import sys
import numpy as np
import pandas as pd
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
FILE = SCR/"nrt_data.tar.gz"
MD5 = "c45af2cf4a821c67363a55d4832013c9"
TOTAL = 407434793
ORIGIN = 2750
STEP = 16.e-6
# Nominal NRT masks, off-pulse ranges and windows in Hewitt et al., Fig. 9 notebook.
BAD = {
    "B1": [7,8,16,21,27,28,32,33,98,99,109,110,111,112,116,0,1,2,78,80,81,115,124,125,126,127],
    "B2": [27,28,33,78,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,98,99,103,111,112,
           0,1,2,35,69,110,124,125,126,127],
    "B3": [15,21,27,28,98,99,102,111,112,0,1,2,9,10,33,75,78,81,90,95,97,124,125,126,127],
}
OFF = {"B1":(6500,10000),"B2":(4000,7000),"B3":(6000,9000)}
SPAN = {"B1":(0,60),"B2":(15,45),"B3":(55,85)}
PLAN = ["intensity.py","intensity.md"]


def pin(name,files,create=False):
    data = {}
    for key in files:
        b = (HERE/key).read_bytes()
        if Path(key).suffix in (".py",".md",".csv",".json"):
            b = b.replace(b"\r\n",b"\n")
        data[key] = hashlib.sha256(b).hexdigest()
    f = HERE/name
    if create and not f.exists():
        f.write_bytes((json.dumps(data,indent=2)+"\n").encode())
    assert data==json.loads(f.read_text())


def bands(name):
    ch = np.setdiff1d(np.arange(128),BAD[name])
    return (ch[::2],ch[1::2])


def span(name):
    return tuple(int(q*1.e-3/STEP) for q in SPAN[name])


def load():
    assert FILE.stat().st_size==TOTAL
    with FILE.open("rb") as f:
        assert hashlib.file_digest(f,"md5").hexdigest()==MD5
    with FILE.open("rb") as f:
        sha = hashlib.file_digest(f,"sha256").hexdigest()
    seen = set()
    with tarfile.open(FILE,"r|gz") as tar:
        for member in tar:
            fname = Path(member.name).name
            name = fname[:2]
            if name not in BAD or fname!=name+".0p6.rb.npy":
                continue
            assert member.isfile() and name not in seen and member.size<500000000
            seen.add(name)
            buf = tar.extractfile(member).read()
            d = np.load(io.BytesIO(buf),allow_pickle=False)
            assert d.ndim==3 and d.shape[:2]==(4,128)
            assert d.shape[2]>=ORIGIN+OFF[name][1]
            yield name,d[:,:,ORIGIN:17000],dict(burst=name,member=member.name,shape=list(d.shape),
                       dtype=str(d.dtype),sha256=hashlib.sha256(buf).hexdigest(),archive=sha)
    assert seen==set(BAD)


def normalize(name,x):
    off = slice(*OFF[name])
    center = x[...,off].mean(axis=-1,keepdims=True,dtype=float)
    scale = x[0,:,off].std(axis=-1,keepdims=True,dtype=float)
    assert np.all(np.isfinite(scale[np.hstack(bands(name))]))
    assert np.all(scale[np.hstack(bands(name))]>0.)
    return (x-center)/np.where(scale>0,scale,1.)


def profile(name,y):
    # y contains I alone. Two interleaved sets and their sum.
    a,b = (y[j].sum(axis=0) for j in bands(name))
    v = np.stack((a,b,a+b))
    return v/v[:,slice(*OFF[name])].std(axis=-1,keepdims=True)


def windows(name,v):
    lo,hi = span(name)
    peaks,p = find_peaks(v[2,lo:hi],height=12.,prominence=8.,distance=5,width=(None,5.),wlen=25)
    peaks += lo
    allowed = np.ones(hi-lo,bool)
    for k in peaks:
        allowed[max(0,k-lo-2):k-lo+3] = False
    for i,k in enumerate(peaks):
        signal = k+np.arange(-1,2)
        ref = np.arange(max(lo,k-32),min(hi,k+33))
        ref = ref[allowed[ref-lo]]
        a,b = v[:2,signal].sum(axis=1)/np.sqrt(3.)
        c,d = v[:2,ref].sum(axis=1)/np.sqrt(max(1,len(ref)))
        yield dict(burst=name,bin=int(k),ms=k*STEP*1.e3,height=v[2,k],
                   width=p["widths"][i],prom=p["prominences"][i],
                   nref=len(ref),peak_a=a,peak_b=b,ref_a=c,ref_b=d,
                   keep=bool(len(ref)>=8 and min(a,b,c,d)>=8.)),signal,ref


def compare(name,df,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=1.e-9,atol=1.e-9)


def products(create=False):
    pin("intensity_lock.json",PLAN)
    data,meta = {},{}
    for name,x,info in load():
        v = profile(name,normalize(name,x[:1])[0])
        assert np.isfinite(v).all()
        data[name],meta[name] = v,info
    for path in ("profiles.npz","archive.json"):
        f = HERE/path
        if path.endswith(".npz"):
            if create and not f.exists():
                np.savez_compressed(f,**data)
            with np.load(f) as stored:
                for k,v in data.items():
                    np.testing.assert_allclose(stored[k],v,rtol=1.e-10,atol=1.e-10)
        else:
            if create and not f.exists():
                f.write_bytes((json.dumps(meta,indent=2,sort_keys=True)+"\n").encode())
            assert meta==json.loads(f.read_text())
    return data


def selections(data,create=False):
    rows = []
    for name in BAD:
        rows.extend(r for r,_,_ in windows(name,data[name]))
    tab = pd.DataFrame(rows)
    compare("peaks",tab,create)
    return tab


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin("intensity_lock.json",PLAN,True)
        raise SystemExit
    tab = selections(products(True),True)
    print(tab.groupby("burst").agg({"bin":"size","keep":"sum","height":"max","nref":"min"}))
    print(tab.groupby("burst")[["peak_a","peak_b","ref_a","ref_b"]].median())
