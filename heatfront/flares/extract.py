"""Find fast rises and measure time-dependent recovery before flattening."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
CACHE = HERE/"scratch"
RADIO = HERE.parent/"radio"/"scratch"
SECONDS = 86400.


def retrieve(sector, download):
    if sector==73:
        row = pd.read_csv(PROJECT/"epoch/tess.csv").iloc[0]
        name = "s73.fits"
    else:
        archive = pd.read_csv(PROJECT/"phase/archive.csv")
        row = archive[archive.name.str.contains(f"-s{sector:04d}-") &
                      archive.name.str.endswith("-s_lc.fits")].iloc[0]
        name = row["name"]
    path = RADIO/name if (RADIO/name).exists() else CACHE/name
    if not path.exists():
        if not download:
            raise FileNotFoundError("Run extract.py --download first")
        r = requests.get(row.url,timeout=(15,100))
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==row.sha256
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row.sha256
    with fits.open(path) as a:
        assert a[0].header["TICID"]==71038757 and a[0].header["SECTOR"]==sector
        hdr = a[1].header
        d = a[1].data
        t = d["TIME"].astype(float) + hdr["BJDREFI"] + hdr.get("BJDREFF",0.)
        x = np.column_stack([d[k].astype(float) for k in ("SAP_FLUX","PDCSAP_FLUX")])
        b = d["SAP_BKG"].astype(float)
        use = (d["QUALITY"]==0) & np.isfinite(t) & np.all(np.isfinite(x) & (x>0),axis=1)
    return t[use],x[use],b[use]


def mad(y):
    return 1.4826*np.nanmedian(np.abs(y-np.nanmedian(y,axis=0)),axis=0)


def baseline(t,x,min_count):
    i = pd.to_timedelta(t-t[0],unit="day")
    return pd.DataFrame(x,index=i).rolling("60min",center=True,min_periods=min_count).median().to_numpy()


def recover(time, x, starts, cadence, cuts, level):
    # For every possible start and every sample within the subsequent 8 min,
    # take a fresh median including injected flux at each point in its local window.
    min_count = 1800//cadence
    width = 2*min_count+3
    k = np.arange(-width//2,width//2+1)
    tests = []
    for part in np.array_split(starts, len(starts)//1024+1):
        ids = np.minimum(part[:,None]+np.arange(480//cadence+2),len(time)-1)
        elapsed = time[ids]-time[part,None]
        idx = np.clip(ids[:,:,None]+k,0,len(time)-1)
        dt = time[idx]-time[ids][:,:,None]
        valid = (idx==ids[:,:,None]+k) & (dt>-1800) & (dt<=1800)
        mult = lambda seconds: 1 + level*(seconds>=0)*np.exp(-np.maximum(0,seconds-240)/300)
        series = np.where(valid[:,:,:,None],x[idx]*mult(time[idx]-time[part,None,None])[:,:,:,None],np.nan)
        base = np.nanmedian(series,axis=2)
        y = x[ids]*mult(elapsed)[:,:,None]/base-1
        above = np.all(y>cuts,axis=-1) & (elapsed<480) & (valid.sum(axis=2)>=min_count)
        tests.append(np.any(above[:,1:] & above[:,:-1] & (np.diff(elapsed)>0)
                            & (np.diff(elapsed)<1.1*cadence),axis=1))
    return np.concatenate(tests)


def groups(t,idx):
    if len(idx):
        return idx[np.r_[True,np.diff(t[idx])>=1800]]
    return idx


def process(sector,download):
    t,x,b = retrieve(sector,download)
    cadence = 200 if sector==73 else 120
    seconds = (t-t[0])*SECONDS
    assert np.all(np.diff(seconds)>0) and abs(np.median(np.diff(seconds))-cadence)<1
    y = x/baseline(t,x,1800//cadence)-1
    cuts = np.maximum(0.01,5*mad(y))
    good = np.isfinite(y).all(axis=1)
    starts = np.flatnonzero(good[:-1]&good[1:]&(np.diff(seconds)<1.1*cadence))
    out = pd.DataFrame(dict(idx=starts,time=t[starts],block=(seconds[starts]//(2*SECONDS)).astype(int)))
    for key, threshold, sign in [("main",cuts,1),("strict",np.maximum(.02,cuts),1),("neg",cuts,-1)]:
        above = np.all(sign*y > threshold,axis=1)
        idx = groups(seconds,starts[above[starts]&above[starts+1]])
        out[key] = np.isin(starts,idx)
    bres = b - baseline(t,b,1800//cadence).ravel()
    out["background"] = np.maximum(abs(bres[starts]),abs(bres[starts+1]))/mad(bres)
    out["lower_rise"] = np.minimum(y[starts],y[starts+1]).min(axis=1)
    for level in (1,2,5):
        out[f"r{level}"] = recover(seconds,x,starts,cadence,cuts,level/100)
    out["sector"] = sector
    out.to_csv(CACHE/f"s{sector}.csv",index=False)
    row = dict(sector=sector, good=len(t), cadence=cadence, sap=cuts[0], pdc=cuts[1], starts=len(starts))
    row.update(out[["main","strict","neg","r1","r2","r5"]].sum().to_dict())
    print(row,flush=True)
    return row


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--download",action="store_true")
    p.add_argument("--followup",action="store_true")
    p.add_argument("--sectors",type=int,nargs="+",choices=[20,59,73],default=[20,59,73])
    args = p.parse_args()
    CACHE.mkdir(exist_ok=True)
    timing = args.sectors if args.followup else [19,60]
    rows = [process(s,args.download) for s in timing]
    pd.DataFrame(rows).to_csv("later_cuts.csv" if args.followup else "cuts.csv",index=False)
