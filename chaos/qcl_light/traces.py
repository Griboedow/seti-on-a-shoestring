"""Digitize Figure 1b-d in Spitz et al. (2021), CC BY 4.0. See protocol.md."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
URL = "https://www.nature.com/articles/s41467-021-23527-9.pdf"
DIGEST = "42805aae7c31687b4778ef7f4f3463cc9281289b8a9f030bb2536cdc524aea79"
N = dict(b=20,c=20,d=25)
KEY = {(0.,.667,1.):"receiver",(1.,0.,0.):"source",(0.,.667,0.):"command",
       (.667,0.,1.):"published"}
VARIANTS = ("mean","midrange","early","late")


def save(name,df,create=False):
    p = HERE/(name+".csv")
    if create and not p.exists():
        df.to_csv(p,index=False,lineterminator="\n",float_format="%.13g")
    pd.testing.assert_frame_equal(df,pd.read_csv(p),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=1.e-10)
    return df


def pin(name,files,create=False):
    hashes = {}
    for item in files:
        b = (HERE/item).read_bytes()
        if not item.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        hashes[item] = hashlib.sha256(b).hexdigest()
    f = HERE/(name+".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(hashes,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==hashes


def plan(create=False):
    pin("plan",["protocol.md","traces.py","reader.py"],create)


def strokes(fetch):
    if (SCR/"deps").is_dir():
        sys.path.insert(0,str(SCR/"deps"))
    from pypdf import PdfReader
    path = SCR/"spitz.pdf"
    if fetch and not path.exists():
        import requests
        r = requests.get(URL,timeout=(15,60))
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==DIGEST
        SCR.mkdir(exist_ok=True)
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIGEST
    p = PdfReader(path).pages[2]
    m,colour = np.eye(3),None
    stack,points = [],[]
    curves,moves = 0,0
    for v,op in p.get_contents().operations:
        if op==b"q":
            stack.append((m,colour))
        elif op==b"Q":
            m,colour = stack.pop()
        elif op==b"cm":
            a,b,c,d,e,f = map(float,v)
            m = m@np.array([[a,c,e],[b,d,f],[0,0,1]])
        elif op==b"RG":
            colour = tuple(round(float(x),3) for x in v)
        elif op in (b"m",b"l"):
            moves += op==b"m"
            points.append((m@np.array([*map(float,v),1]))[:2])
        elif op==b"c" and points:
            ctrl = [points[-1]]+[(m@np.array([*map(float,v[i:i+2]),1]))[:2] for i in [0,2,4]]
            t = np.arange(1,17)/16
            shape = np.stack([(1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3],axis=1)
            points.extend(shape@np.array(ctrl))
            curves += 1
        elif op in (b"S",b"s",b"n",b"f",b"B",b"f*",b"b",b"B*"):
            if len(points)-15*curves>300 and colour in KEY and op==b"S":
                x,y = np.array(points).T
                if x.min()>340 and x.max()<470 and np.ptp(x)>100 and np.ptp(y)>1:
                    panel = "b" if min(y)>640 else "c" if min(y)>530 else "d"
                    yield panel,KEY[colour],curves,moves,x,y
            points = []
            curves,moves = 0,0


def digitize(fetch=False):
    result,records = {},[]
    for name,key,curves,moves,x,y in strokes(fetch):
        # A few Bezier control points turn back within less than half an output bin.
        backward = np.max(np.maximum.accumulate(x)-x)*N[name]*200/np.ptp(x)
        assert backward<.5
        t,inv,num = np.unique(x,return_inverse=True,return_counts=True)
        center = np.bincount(inv,weights=y)/num
        lo,hi = np.full_like(t,np.inf),np.full_like(t,-np.inf)
        np.minimum.at(lo,inv,y)
        np.maximum.at(hi,inv,y)
        records.append(dict(panel=name,trace=key,vertices=len(x)-15*curves,curves=curves,
                            subpaths=moves,columns=len(t),low=t[0],high=t[-1],back_ns=10*backward))
        r = (t-t[0])/np.ptp(t)
        grid = np.arange(N[name]*200)+.5
        arr = []
        for method in VARIANTS:
            u = grid+{"early":-1,"late":1}.get(method,0)
            a = (lo+hi)/2 if method=="midrange" else center
            arr.append(np.interp(u/len(u),r,a).reshape(N[name],200))
        assert name+"_"+key not in result
        result[name+"_"+key] = np.stack(arr)
    assert len(result)==10
    return result,pd.DataFrame(records)


def packet(create=False,raw=False,fetch=False):
    plan()
    p = HERE/"displays.npz"
    if raw or create or fetch:
        data,info = digitize(fetch)
        save("positions",info,create)
        if create and not p.exists():
            np.savez_compressed(p,**data)
        with np.load(p) as f:
            assert set(f.files)==set(data)
            for k,v in data.items():
                np.testing.assert_allclose(f[k],v,rtol=0,atol=1.e-7)
    with np.load(p) as f:
        return dict(f)


if __name__=="__main__":
    data,info = digitize("--fetch" in sys.argv)
    print(info.to_string(index=False))
