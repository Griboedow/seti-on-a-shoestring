"""Independent TESS follow-up of the winning seven-orbit pair using fixed phases."""
import concurrent.futures,hashlib,io,sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from astropy.io import fits
from photometry import ROOT,query
import search as s

SECTORS=(14,15,16,26,40,41,54,55,56,74,75,80,81,82,94,95,96,107,108,109)
TARGETS={897.01:268924036,1818.01:351803452}

def locate(pair):
    tic,i=pair
    t=f"{tic:016d}"
    p="/".join(t[j:j+4] for j in range(0,16,4))
    pref=f"tess/public/tid/s{i:04d}/{p}/"
    xml=ET.fromstring(query(ROOT,params={"list-type":2,"prefix":pref}))
    return [ROOT+x.text for x in xml.findall(".//{*}Key") if x.text.endswith("-s_lc.fits")]

def process(url):
    data=query(url)
    with fits.open(io.BytesIO(data),memmap=False) as ff:
        sect=ff[0].header["SECTOR"]
        tic=ff[0].header["TICID"]
        lc=ff[1].data
        t=lc["TIME"].astype(float)+ff[1].header["BJDREFI"]+ff[1].header.get("BJDREFF",0.)-2454900.
        flux=lc["PDCSAP_FLUX"].astype(float)
        err=lc["PDCSAP_FLUX_ERR"].astype(float)
        mask=(lc["QUALITY"]==0)&np.isfinite(t)&np.isfinite(flux)&np.isfinite(err)
        df=pd.DataFrame(dict(tic=tic,sector=sect,tn=t[mask],flux=flux[mask],sigma=err[mask]))
    return dict(tic=tic,sector=sect,url=url,sha256=hashlib.sha256(data).hexdigest(),usable=int(mask.sum())),df

def fetch():
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        urls=sum(list(pool.map(locate,[(tic,i) for tic in TARGETS.values() for i in SECTORS])),[])
        print("Downloading",len(urls),"light curves",flush=True)
        rows=list(pool.map(process,urls))
    pd.DataFrame([x[0] for x in rows]).to_csv("tess_files.csv",index=False)
    sample=pd.concat([x[1] for x in rows]).sort_values(["tic","tn"])
    sample.to_csv("tess_samples.csv.gz",index=False,float_format="%.12g")

def measure(g,k,t0,period,dur):
    # No timing or phase optimization. Use the same transit numbering as Holczer.
    t=g.tn.to_numpy()
    cols=[]
    for n in np.unique(np.rint((t-t0)/period).astype(int)):
        offset=(t-(t0+n*period))/dur
        ind=np.abs(offset)<1.75
        x=offset[ind]
        inside=abs(x)<=.30
        left=x<-.75
        right=x>.75
        if min(left.sum(),right.sum())<8 or inside.sum()<8:continue
        sub=g.iloc[np.flatnonzero(ind)]
        flux=sub.flux.to_numpy()
        baseline=np.interp(x[inside],[np.median(x[left]),np.median(x[right])],[np.median(flux[left]),np.median(flux[right])])
        depth=1e6*np.mean(1.-flux[inside]/baseline)
        err=1e6*np.sqrt(np.sum((sub.sigma.to_numpy()[inside]/baseline)**2))/inside.sum()
        cols.append(dict(KOI=k,N=n,tn=t0+n*period,depth_ppm=depth,core_err_ppm=err,ncore=inside.sum(),sector=sub.sector.iloc[0]))
    return pd.DataFrame(cols)

def run():
    if "--download" in sys.argv or not Path("tess_samples.csv.gz").exists():fetch()
    sample=pd.read_csv("tess_samples.csv.gz")
    raw,meta,_=s.load()
    sets=s.prepare(raw,meta);keys=sets[7][0]
    aa,bb=map(lambda stage:s.make_profiles(raw,sets,stage)[7],[0,1])
    i,j=[keys.index(k) for k in TARGETS]
    shift=int(pd.read_csv("exhaustive.csv").loc[lambda t:t.length==7,"roll_B_by"].iloc[0])
    references=s.normalize(np.stack([aa[i],bb[i],np.roll(aa[j],shift),np.roll(bb[j],shift)]))
    template=s.normalize(references.sum(axis=0))
    all_events=[]
    validation=[]
    for k,tic in TARGETS.items():
        g=sample.loc[sample.tic==tic]
        if g.empty:continue
        n,t,_,_,_=raw[k][0]
        per=meta.at[k,"Per"]
        t0=np.median(t-n*per)
        d=measure(g,k,t0,per,meta.at[k,"Dur"]/24.)
        if d.empty:continue
        all_events.append(d)
        counts=np.bincount(d.N.to_numpy()%7,minlength=7)
        rec=dict(KOI=k,tic=tic,sectors=g.sector.nunique(),epochs=len(d),min_count=counts.min(),median_ppm=d.depth_ppm.median(),rms_scatter_ppm=d.depth_ppm.std(),median_core_err_ppm=d.core_err_ppm.median())
        if counts.min()>=1:
            y,scale=s.detrend(d.tn.to_numpy(),d.depth_ppm.to_numpy())
            profile=s.normalize(s.profile(d.N.to_numpy(),y,7))
            if k==1818.01:profile=np.roll(profile,shift)
            corr=references@profile
            phase_scores=np.array([template@np.roll(profile,j) for j in range(7)])
            rec["shifts_ge"]=int(np.sum(phase_scores>=phase_scores[0]-1.e-12))
            # The noise comparison assumes an unchanged signal relative to mean depth.
            unscaled=[]
            for nn,tt,yy,_,_ in raw[k]:
                normalized,scale0=s.detrend(tt,yy)
                counts0=np.bincount(nn%7,minlength=7)
                unscaled.append(s.project(np.bincount(nn%7,weights=normalized*scale0,minlength=7)/counts0))
            rec["kepler_rms_fraction"]=np.std(np.mean(unscaled,axis=0))
            rec["if_same_fraction_ppm"]=rec["kepler_rms_fraction"]*rec["median_ppm"]
            rec.update(dict(r_718early=corr[0],r_718late=corr[1],r_961early=corr[2],r_961late=corr[3],r_mean_template=template@profile))
        validation.append(rec)
        print(k,counts,rec)
    pd.concat(all_events).to_csv("tess_events.csv",index=False,float_format="%.9g")
    pd.DataFrame(validation).to_csv("tess_check.csv",index=False,float_format="%.8g")
if __name__=="__main__":run()
