"""Stage TESS fast-cadence measurements with a separate selection and validation."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
TIC = 158318859
WIDTHS = (1,2,3,6,12,24)
PARTS = {"early":(40,41),"later":(53,54,55)}
PRODUCTS = {40:("2021175071901","0211"),41:("2021204101404","0212"),
            53:("2022164095748","0226"),54:("2022190063128","0227"),
            55:("2022217014003","0242")}


def pin(name,files,create=False):
    rec = {}
    for item in files:
        b = (HERE/item).read_bytes()
        if not item.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        rec[item] = hashlib.sha256(b).hexdigest()
    p = HERE/(name+".json")
    if create and not p.exists():
        p.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(p.read_text())==rec


def save(name,df,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=1.e-10)
    return df


def read(s,fetch=False):
    timestamp,version = PRODUCTS[s]
    name = f"tess{timestamp}-s{s:04d}-{TIC:016d}-{version}-a_fast-lc.fits"
    url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04d}/0000/0001/5831/8859/"+name
    path = SCR/name
    if fetch and not path.exists():
        SCR.mkdir(exist_ok=True)
        for t in range(3):
            try:
                reply = requests.get(url,timeout=(15,80))
                reply.raise_for_status()
                assert reply.status_code==200 and len(reply.content)>8_000_000
                path.write_bytes(reply.content)
                break
            except requests.RequestException:
                if t==2:
                    raise
                time.sleep(2**t)
    with fits.open(path,memmap=False) as f:
        h = f[0].header
        assert h["SECTOR"]==s and h["TICID"]==TIC
        d = f[1].data
        c = d["CADENCENO"].astype(int)
        assert np.all(np.diff(c)>0)
        tick = float(f[1].header["TIMEDEL"])*86400
        assert abs(tick-20)<.05
        y = np.array([d["SAP_FLUX"],d["PDCSAP_FLUX"]],np.float32)
        ok = (d["QUALITY"]==0)&np.isfinite(d["TIME"])&(np.isfinite(y)&(y>0)).all(axis=0)
        assert np.all(np.diff(d["TIME"][ok])>0)
        z = np.full((2,c[-1]-c[0]+1),np.nan,np.float32)
        z[:,c[ok]-c[0]] = y[:,ok]
        rec = dict(sector=s,first=c[0],last=c[-1],entries=len(c),valid=ok.sum(),seconds=tick,
                   crowd=f[1].header.get("CROWDSAP",np.nan),url=url,
                   sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return rec,z


def packet(part,create=False,raw=False,fetch=False):
    which = PARTS[part]
    dest = HERE/(part+".npz")
    if create or raw or fetch:
        with ThreadPoolExecutor(3) as pool:
            result = list(pool.map(lambda s:read(s,fetch),which))
        save(part,pd.DataFrame([m for m,x in result]),create)
        data = {str(s):x for s,(m,x) in zip(which,result,strict=True)}
        if create and not dest.exists():
            np.savez_compressed(dest,**data)
        with np.load(dest) as f:
            for k,v in data.items():
                np.testing.assert_array_equal(f[k],v)
    df = pd.read_csv(HERE/(part+".csv"))
    assert tuple(df.sector)==which
    with np.load(dest) as f:
        out = {}
        for r in df.itertuples():
            y = f[str(r.sector)].astype(float)
            assert y.shape==(2,r.last-r.first+1) and np.isfinite(y).all(axis=0).sum()==r.valid
            out[r.sector] = (r.first,y)
    return out


def binning(row,w,align=12):
    start,y = row
    x = y[:,(-start)%(align*w):]
    return x[:,:w*(x.shape[1]//w)].reshape(2,-1,w).mean(axis=-1)


def energy(y):
    d = y[:,:12*(y.shape[1]//12)].reshape(2,-1,12)
    d = d[:,np.isfinite(d).all(axis=(0,2))]
    if not d.shape[1]:
        return 0,np.full(2,np.nan)
    p = 2*np.arange(6)+(np.arange(6)+np.arange(2)[:,None])%2
    e = np.diff(np.log(d[:,:,p]),axis=-1)**2
    s = np.sign(e[:,:,:,::2].mean(axis=-1)-e[:,:,:,1::2].mean(axis=-1))
    return d.shape[1],(.5+.5*s*np.array([1,-1])).mean(axis=(1,2))


def scores(visits,widths):
    rows = []
    for s,row in visits.items():
        for w in widths:
            n,a = energy(binning(row,w))
            rows.append(dict(sector=s,width=w,seconds=20*w,words=n,sap=a[0],pdc=a[1],
                             floor=min(a),eligible=n>=200))
    return pd.DataFrame(rows)


def selection(early,create=False):
    t = save("selection",scores({41:early[41]},WIDTHS),create)
    return int(t.loc[t[t.eligible].floor.idxmax(),"width"])


def plan(create=False):
    pin("plan",["protocol.md","fast.py","model.py","study.py","../mv_gate/window.py",
                "../mv_gate/series.npz","../mv_gate/observations.csv","../reference_prediction/A.npz"],
        create)


def choice(create=False):
    pin("choice_lock",["plan.json","early.csv","early.npz","selection.csv","development.csv",
                       "kepler.csv"],create)
