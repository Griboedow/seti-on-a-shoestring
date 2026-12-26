"""Re-estimate floors using HFI bandpasses, reported beam widths and interleaved trial angles."""
import hashlib

import numpy as np
import pandas as pd
import requests
from astropy.constants import c
from astropy.io import fits as instrument
from scipy.integrate import trapezoid

from forecast import TG, contrast
from mapdata import CACHE,target_positions
from mapfit import BANDS,THETA,fits,patch,pixels,summarize

URL="https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/HFI_RIMO_R3.00.fits"
SHA="deb55a5c6f76a8578e86c122f56c3f61998b803818b09c4f3e709897881fe222"


def model():
    data=CACHE/"hfi.fits"
    if not data.exists():
        r=requests.get(URL,timeout=60)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==SHA
        data.write_bytes(r.content)
    assert hashlib.sha256(data.read_bytes()).hexdigest()==SHA
    return instrument.open(data)


def conversion(h,channel,band,temps):
    tab=h["BANDPASS_"+channel].data
    freq=tab["WAVENUMBER"].astype(float)*c.cgs.value/1e9
    keep=(freq>0)
    trans=tab["TRANSMISSION"].astype(float)[keep]
    freq=freq[keep]
    assert np.all(trans>=0) and np.all(np.diff(freq)>=0)
    integrate=lambda y: trapezoid(trans*y,freq)
    # Use the same numerical intensity scales as mapfit.py.
    derivative=lambda x: (contrast(x,TG+1e-4)-contrast(x,TG-1e-4))/(2e-4)
    reference=band/freq if band==545 else derivative(freq)/derivative(band)
    norm=integrate(reference)
    out={"band":band,"channel":channel}
    for key,t in temps.items():
        out[key]=integrate(contrast(freq,t)/contrast(band,t))/norm
    return out


def run(fraction=.75):
    geom=pd.read_csv("geometry.csv").query("map=='ql3' and kind=='sampled'").set_index("GHz")
    temp={"minimum":5,"hot":28,**{f"geometry{r}":geom.loc[r,"mean_K"] for r in (3,4)}}
    with model() as h:
        beam={int(a["FREQUENCY"][0]):a["FWHM"] for a in h["MAP_PARAMS"].data}
        tab=pd.DataFrame([conversion(h,key,b,temp) for b,key in
                          [(545,"F545"),(353,"F353"),(353,"PSB353")]])
    tab["FWHM"]=tab.band.map(beam)
    print(tab)
    tab.to_csv("conversion.csv",index=False,float_format="%.8g")
    scale=tab.groupby("band").min()
    cfg,centers=target_positions()
    pred=pd.read_csv("forecast.csv").set_index("name")
    alt=pred.copy()
    for b in BANDS:
        for r in (3,4):
            pred[f"S{b}_{r}"]*=scale.loc[b,"minimum"]
            alt.loc["G 249-36",f"S{b}_{r}"]=geom.loc[r,f"S{b}"]*scale.loc[b,f"geometry{r}"]
    a=THETA+np.pi/8
    inj=np.vstack(([0.,0.],np.stack((np.cos(a),np.sin(a)),1)))
    sky,maps=pixels()
    result=[]
    for (_,row),center in zip(cfg.iterrows(),centers):
        xy,data=patch(sky,maps,center)
        for k,b in enumerate(BANDS):
            pts,response=fits(xy,data[:,k],width=beam[b],inject=inj)
            out=summarize(row,b,pred,pts,response,positive=True,fraction=fraction)
            out["mode"]="integrated"
            result.append(out)
            if row["name"]=="G 249-36":
                out=summarize(row,b,alt,pts,response,positive=True,fraction=fraction)
                out["mode"]="fitted"
                result.append(out)
    tab=pd.DataFrame(result)
    tab.to_csv("secondary.csv" if fraction==.75 else "half.csv",index=False,float_format="%.8g")
    print(tab[tab.name=="G 249-36"].to_string(index=False))
    select=tab.query("control==0 and mode=='integrated'")
    for f in ("flag3","flag4"):
        test=select.groupby("name")[f].all()
        print(f,select[f].astype(int).groupby(select.GHz).sum().to_dict(),"both",test.sum())


if __name__=="__main__":
    run()
    run(.50)
