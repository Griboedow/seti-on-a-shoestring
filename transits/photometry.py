"""Re-estimate selected transit depths from MAST long-cadence SAP and PDC-SAP photometry.

Run with --download to refresh the extracted samples. Without it, reuse the local snapshot.
Photometry and Holczer catalog reflect the same telescope observations.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib,io,sys
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import search

ROOT="https://stpubdata.s3.amazonaws.com/"
PAIRS=(1,4)
def query(url,**kwargs):
    s=requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    resp=s.get(url,timeout=60,**kwargs)
    resp.raise_for_status()
    return resp.content

def filelist(kic):
    name=f"{int(kic):09d}"
    prefix="kepler/public/lightcurves/"+name[:4]+"/"+name+"/"
    root=ET.fromstring(query(ROOT,params={"list-type":2,"prefix":prefix}))
    assert root.find("{*}IsTruncated").text=="false"
    return [ROOT+el.text for el in root.findall(".//{*}Key") if el.text.endswith("_llc.fits")]

def process(url):
    data=query(url)
    with fits.open(io.BytesIO(data),memmap=False) as ff:
        q=ff[0].header["QUARTER"]
        kic=ff[0].header["KEPLERID"]
        lc=ff[1].data
        t=lc["TIME"].astype(float)+ff[1].header["BJDREFI"]+ff[1].header.get("BJDREFF",0.)-2454900.
        sap,pdc=lc["SAP_FLUX"].astype(float),lc["PDCSAP_FLUX"].astype(float)
        mask=(lc["SAP_QUALITY"]==0)&np.isfinite(t)&np.isfinite(sap)&np.isfinite(pdc)
        df=pd.DataFrame(dict(kic=kic,quarter=q,tn=t[mask],sap=sap[mask],pdc=pdc[mask]))
    return dict(kic=kic,quarter=q,url=url,sha256=hashlib.sha256(data).hexdigest(),usable=int(mask.sum())),df

def fetch(kois,meta):
    with ThreadPoolExecutor(5) as pool:
        urls=sum(list(pool.map(filelist,[meta.at[k,"KIC"] for k in kois])),[])
        print("Downloading",len(urls),"light curves",flush=True)
        rows=list(pool.map(process,urls))
    manifest=pd.DataFrame([x[0] for x in rows])
    if Path("mast_files.csv").exists() and "--download" not in sys.argv:
        manifest=pd.concat([pd.read_csv("mast_files.csv"),manifest])
    manifest.drop_duplicates("url",keep="last").sort_values(["kic","quarter"]).to_csv("mast_files.csv",index=False)
    sample=pd.concat([x[1] for x in rows]).sort_values(["kic","tn"])
    if Path("mast_samples.csv.gz").exists() and "--download" not in sys.argv:
        sample=pd.concat([pd.read_csv("mast_samples.csv.gz"),sample])
    sample.sort_values(["kic","tn"]).to_csv("mast_samples.csv.gz",index=False,float_format="%.12g")

def measure(group,raw,meta,k):
    t=group.tn.to_numpy()
    duration=meta.at[k,"Dur"]/24.
    rows=[]
    for stage,(nn,tt,yy,_,oc) in enumerate(raw[k]):
        for n,t0,y,resid in zip(nn,tt,yy,oc):
            # Include measured transit timing offsets, no fitted depth or duration variations.
            center=t0+resid/1440.
            small=np.abs(t-center)<1.75*duration
            x=(t[small]-center)/duration
            inside=np.abs(x)<=.30
            left=x<-.75
            right=x>.75
            if min(left.sum(),right.sum())<3 or inside.sum()<2:continue
            rec=dict(KOI=k,N=n,tn=t0,stage=stage,catalog_TPV=y,ncore=inside.sum())
            for yname in ["sap","pdc"]:
                flux=group[yname].to_numpy()[small]
                baseline=np.interp(x[inside],[np.median(x[left]),np.median(x[right])],[np.median(flux[left]),np.median(flux[right])])
                rec[yname+"_ppm"]=1e6*np.mean(1.-flux[inside]/baseline)
            rows.append(rec)
    return rows

if __name__=="__main__":
    raw,meta,_=search.load()
    tops=pd.read_csv("validation.csv").set_index("rank").loc[list(PAIRS)]
    tops.index=["early_1","early_4"]
    extra=pd.read_csv("exhaustive.csv").loc[lambda t:t.length==7]
    extra.index=["all_7"]
    tops=pd.concat([tops,extra])
    kois=sorted(tops.KOI_A.tolist()+tops.KOI_B.tolist())
    if "--download" in sys.argv or not Path("mast_samples.csv.gz").exists():
        fetch(kois,meta)
    else:
        have=set(pd.read_csv("mast_files.csv").kic)
        need=[k for k in kois if meta.at[k,"KIC"] not in have]
        if need:fetch(need,meta)
    sample=pd.read_csv("mast_samples.csv.gz")
    rows=[]
    for k in kois:
        rows+=measure(sample.loc[sample.kic==meta.at[k,"KIC"]],raw,meta,k)
    events=pd.DataFrame(rows)
    events.to_csv("reextracted_events.csv",index=False,float_format="%.9g")
    results=[]
    for rank,pair in tops.iterrows():
        for var in ["sap_ppm","pdc_ppm"]:
            profiles=[]
            rec=dict(selection=rank,photometry=var)
            for s in [0,1]:
                for label in "AB":
                    k=pair["KOI_"+label]
                    sub=events.loc[(events.KOI==k)&(events.stage==s)]
                    n=sub.N.to_numpy()
                    assert np.bincount(n%pair.length,minlength=pair.length).min()>0
                    y,scale=search.detrend(sub.tn.to_numpy(),sub[var].to_numpy())
                    v=search.normalize(search.profile(n,y,pair.length))
                    if label=="B":v=np.roll(v,pair.roll_B_by)
                    profiles.append(v)
                    rec[f"n_{label}_{s}"]=len(sub)
                    rec[f"median_ppm_{label}_{s}"]=sub[var].median()
            a,b,u,v=profiles
            rec.update(dict(r_early=a@b,r_late=u@v,r_AA=a@u,r_BA=b@u,r_AB=a@v,r_BB=b@v,min_r=min(a@u,b@u,a@v,b@v)))
            results.append(rec)
    check=pd.DataFrame(results)
    check.to_csv("reextracted_check.csv",index=False,float_format="%.8g")
    print(check.round(3).to_string(index=False))
