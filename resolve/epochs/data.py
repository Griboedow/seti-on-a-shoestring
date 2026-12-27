"""Align the frozen wing loss with total flux on exactly the same exposures."""
import os
for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key]="1"

from pathlib import Path
import sys
import hashlib

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
LIGHT=HERE.parent/"light"
sys.path.insert(0,str(LIGHT))
from wing import study,D,inputs,CACHE

EVENTS=pd.read_csv(PROJECT/"smear/events.csv")
NAMES=("wing","total","expected_A","expected_total")


def support(d):
    """Match to the actual training set using no flux or dip amplitudes."""
    pos=d[["x","y"]].to_numpy()
    idx=d["index"].to_numpy()
    dist=np.zeros(len(d))
    limit=np.zeros(len(d))
    for k in range(8):
        test=(d.fold==k).to_numpy()
        train=(d.quiet.to_numpy()&((idx<idx[test].min()-49)|(idx>idx[test].max()+49)))
        z=pos/np.std(pos[train],axis=0)
        dist[test]=cKDTree(z[train]).query(z[test])[0]
        limit[test]=np.quantile(dist[test&d.quiet.to_numpy()],.95)
    return dist,limit


def load():
    d=pd.read_csv(LIGHT/"cadences.csv")
    idx=d["index"].to_numpy()
    name,digest,_=next(inputs())
    path=CACHE/name
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    with fits.open(path) as hd:
        raw=hd[1].data
        dt=hd[1].header["TIMEDEL"]
        pixels=raw["FLUX"][idx][:,hd[2].data%2==1]
        assert np.isfinite(pixels).all() and (raw["QUALITY"][idx]==0).all()
        total=pixels.sum(axis=1,dtype=float)
        d["total"]=-np.log(total)
        t=raw["TIME"][idx].astype(float)
        d["time"]=t
        d["x"]=raw["POS_CORR1"][idx].astype(float)
        d["y"]=raw["POS_CORR2"][idx].astype(float)
        d["cadence"]=raw["CADENCENO"][idx]
    boxes=[]
    for e in EVENTS.itertuples():
        offset=t-e.bkjd
        r=e.duration_hours/48
        overlap=np.maximum(0,np.minimum(offset+dt/2,r)-np.maximum(offset-dt/2,-r))
        boxes.append(e.depth_ppm*1.e-6*overlap/dt)
    H=np.array(boxes).T
    np.testing.assert_allclose(H.sum(axis=1),d.template,atol=1.e-14)
    amount=D*d.template
    # Finite loss on A in the fitted estimator, at the actual timestamps.
    d["expected_A"]=((d.wing_dot-amount*d.A_dot)/(d.wing_fraction-amount*d.A_fraction)
                     -d.wing_dot/d.wing_fraction-np.log1p(-amount*d.A_fraction/d.wing_fraction))
    d["expected_total"]=-np.log1p(-amount)
    d["wing"]=d.loss
    d["distance"],d["limit"]=support(d)
    d["supported"]=d.distance<=d.limit
    X=study.nuisance(t,d.x.to_numpy()/.1,d.y.to_numpy()/.1)
    return d,X,H
