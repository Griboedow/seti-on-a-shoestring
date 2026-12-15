"""Extract sharp flare candidates from TESS short-cadence data.

No delayed-flux cut is applied. Require complete sampling and quality coverage.
"""
from pathlib import Path
import numpy as np,pandas as pd
from numpy.lib.stride_tricks import sliding_window_view
from get_data import CACHE,load

RAD=64
HALF=4
XX=np.arange(-HALF,HALF+1)
X=np.stack([XX**i for i in range(3)],axis=1)
PROJ=np.eye(len(XX))-X@np.linalg.pinv(X)
KIND=("flux","sap","bg","cx","cy")
def sigma(x):
    return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))

def extract(row,lc):
    n,t=lc["n"],lc["t"]
    # Censor poor cadences, not the magnitude of later brightness changes.
    valid=(lc["q"]==0)&np.isfinite(t)&np.isfinite(lc["flux"])&np.isfinite(lc["sap"])
    adj=valid[1:]&valid[:-1]&(np.diff(n)==1)
    noiseless=[]
    scales=[]
    for field in KIND:
        y=lc[field]
        noise=sigma(np.diff(y)[adj])/np.sqrt(2.)
        if not np.isfinite(noise) or noise<=0:
            noise=np.nan
        noiseless.append((y-np.nanmedian(y[valid]))/noise)
        scales.append(noise)
    data=np.array(noiseless)
    p,sap=data[:2]
    ids=np.arange(RAD,len(t)-RAD)
    cont=(n[ids+RAD]-n[ids-RAD]==2*RAD)
    complete=sliding_window_view(valid,2*RAD+1).all(axis=1)
    ids=ids[cont&complete]
    # Choose the earliest high, impulsive peak in each 130-minute trigger interval.
    ids=ids[(p[ids]>p[ids-1])&(p[ids]>=p[ids+1])&(p[ids]>p[ids-2]+5.)&(p[ids]>=p[ids+2])]
    before=np.median(p[ids[:,None]+np.arange(-12,-4)],axis=1)
    core=p[ids[:,None]+XX]
    curvature=core@PROJ[:,HALF]
    sapcurv=sap[ids[:,None]+XX]@PROJ[:,HALF]
    keep=((p[ids]-before>=8.)&(p[ids+1]-before>=3.)&(curvature>3.)&(sapcurv>2.))
    ids=ids[keep]
    last=-np.inf
    rows=[];arr=[]
    for i in ids:
        if n[i]-last<65:continue
        last=n[i]
        snippet=data[:,i-RAD:i+RAD+1]
        peak=snippet[0,RAD]-np.median(snippet[0,RAD-12:RAD-4])
        amp=np.linalg.norm(PROJ@snippet[0,RAD+XX])
        rel=peak*scales[0]/np.nanmedian(lc["flux"][i-12:i-4])
        rows.append(dict(name=row.Name,tic=row.archive_tic,sector=row.sector,half=row.half,btjd=t[i],cadence_number=n[i],
                         relative_peak=rel,peak_noise=peak,sharp_noise=amp,noise_ppm=1.e6*scales[0]/np.nanmedian(lc["flux"][valid])))
        arr.append(snippet)
    return rows,arr,dict(name=row.Name,tic=row.archive_tic,sector=row.sector,half=row.half,
                         clean=int(valid.sum()),complete_centers=int((cont&complete).sum()),triggers=len(ids),retained=len(rows))

def run():
    products=pd.read_csv("products.csv")
    quality=[];rows=[];arr=[]
    for r in products.itertuples():
        e,x,stat=extract(r,load(r))
        rows.extend(e);arr.extend(x);quality.append(stat)
    df=pd.DataFrame(rows)
    df.index.name="event"
    df.to_csv("events.csv",float_format="%.12g")
    q=pd.DataFrame(quality)
    q.to_csv("coverage.csv",index=False)
    np.savez_compressed(CACHE/"snippets.npz",y=np.array(arr))
    print(q[["clean","complete_centers","triggers","retained"]].sum())
    print(df.groupby(["name","half"]).size().unstack().to_string())
    print(df.groupby("half").agg(n=("name","size"),days=("btjd",lambda x:np.floor(x).nunique())))
    print("Nonfinite cells by column",np.sum(~np.isfinite(arr),axis=(0,2)))
if __name__=="__main__":run()
