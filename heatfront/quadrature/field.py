"""Inject known clock amplitudes into simultaneous TESS comparison fields."""
import hashlib
from pathlib import Path
import time

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
import requests

from measure import HERE,PROJECT,load,path,extended,solve,metrics

ARCH=PROJECT/"shutterloss"


def files():
    data=pd.concat([pd.read_csv(ARCH/f"batch{i}_{phase}_files.csv")
                    for i in (1,2,3) for phase in ("early","late")])
    src=data.merge(pd.read_csv(ARCH/"targets.csv"),on="tic")
    chosen=src.query("group=='bright' and status=='ok' and sector in (59,60,73)")
    assert len(chosen)==20
    return chosen.sort_values(["sector","tic"])


def get(rec):
    name=Path(rec.slow).name
    file=ARCH/"scratch"/name
    if not file.exists():
        file=HERE/"scratch"/name
        if not file.exists():
            file.parent.mkdir(exist_ok=True)
            r=requests.get("https://stpubdata.s3.amazonaws.com/"+rec.slow,timeout=(15,100))
            r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==rec.slow_hash
            file.write_bytes(r.content)
            time.sleep(2)
    assert hashlib.sha256(file.read_bytes()).hexdigest()==rec.slow_hash
    return file


def window(file):
    with fits.open(file) as h:
        d=h[1].data
        data=np.column_stack([d[k].astype(float) for k in (
            "SAP_FLUX","MOM_CENTR1","MOM_CENTR2","POS_CORR1","POS_CORR2")])
        time=d["TIME"].astype(float)+h[1].header["BJDREFI"]+h[1].header.get("BJDREFF",0.)
        corr=d["TIMECORR"].astype(float)
        valid=(d["QUALITY"]==0)&np.isfinite(data).all(axis=1)&np.isfinite(time+corr)
        a=h[2].header
        J=WCS(a,naxis=2).celestial.pixel_scale_matrix*3600
        ev,v=np.linalg.eigh(J.T@J)
        axis=v[:,0]*np.sign(v[1,0])
        info=dict(camera=h[0].header["CAMERA"],ccd=h[0].header["CCD"],mag=h[0].header["TESSMAG"],
                  ratio=np.sqrt(ev[1]/ev[0]),crowd=h[1].header["CROWDSAP"])
    return time[valid]-corr[valid],corr[valid],data[valid],axis,info


def run():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    starts=pd.read_csv(HERE.parent/"flares/later_events.csv")
    starts=pd.concat([starts,pd.read_csv(HERE.parent/"flares/events.csv")])
    rows=[]
    for sector,fields in files().groupby("sector"):
        events=starts[starts.sector==sector].time.values
        x,y,c,_=load(sector)
        coefficients=solve(extended(x,y,c,clock,events,True,2).sum(axis=0))
        times,delays,_,pred,meta=window(path(sector))
        np.testing.assert_allclose(times+delays,x,rtol=0,atol=1e-8)
        b=.003106*meta["crowd"]
        observed,separation=metrics(coefficients,pred,b)
        side=metrics(coefficients,np.array([-pred[1],pred[0]]),b)[0]
        for rec in fields.itertuples():
            t,_,data,axis,info=window(get(rec))
            idx=np.searchsorted(times,t)
            close=np.minimum(abs(t-times[np.maximum(idx-1,0)]),abs(t-times[np.minimum(idx,len(times)-1)]))
            use=close<=2/1440
            data=data[use]
            t=t[use]+np.interp(t[use],times,delays)
            theta=2*np.pi*(t-clock.epoch)/clock.period
            wave=np.column_stack([f(theta*j) for j in (1,2) for f in (np.cos,np.sin)])
            contribution=wave@coefficients[:,0]
            sap=data[:,0]/np.median(data[:,0])
            corrected=data[:,1:3]-data[:,3:5]
            center=np.median(corrected,axis=0)
            for tag,offset,sep in [("mean",0.,0.),("displaced",.1,0.),("planted",0.,separation)]:
                delta=contribution*offset+sep*b*np.sin(theta)
                new=sap+contribution
                moment=(corrected-center)*sap[:,None]+delta[:,None]*axis
                orig=data.copy()
                orig[:,0]=new
                orig[:,1:3]=center+data[:,3:5]+moment/new[:,None]
                # Ensure ideal excess positions are constant unless a phase lag was planted.
                check=(orig[:,1:3]-center-orig[:,3:5])*new[:,None]
                np.testing.assert_allclose(moment,check,rtol=0,atol=1e-11)
                blocks=extended(t,orig,center,clock,events,True,2)
                fit=solve(blocks.sum(axis=0))
                along=metrics(fit,axis,b)[0]
                across=metrics(fit,np.array([-axis[1],axis[0]]),b)[0]
                rows.append(dict(tic=rec.tic,sector=sector,case=tag,**info,common=len(t),blocks=len(blocks),
                                 target=observed,target_perp=side,along=along,across=across,
                                 exceeds=abs(along)>=abs(observed),
                                 longer=np.hypot(along,across)>=np.hypot(observed,side),
                                 same_half=along/observed>=.5))
    result=pd.DataFrame(rows)
    print(result.groupby(["case","sector"])[["common","exceeds","longer","same_half"]].sum())
    print(result.query('case=="mean"')[["tic","sector","camera","ratio","target","along","across"]].to_string(index=False))
    result.to_csv("field.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
