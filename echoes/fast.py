"""Check the frozen delays with contemporaneous 20-second TESS photometry.

These overlap with the two-minute exposures and are not an independent sample.
"""
from pathlib import Path
import numpy as np,pandas as pd
from followup_data import FOLLOW
from get_data import load,acquire
from extract import sigma
import analysis as a

DX=np.arange(-24,25)
X=np.stack([DX**i for i in range(3)],axis=1)
PROJECT=np.eye(len(DX))-X@np.linalg.pinv(X)

def compute(g,slow_epochs,minutes):
    t=g["t"]
    n=g["n"]
    flux=g["flux"]
    valid=(g["q"]==0)&np.isfinite(t)&np.isfinite(flux)
    good=np.flatnonzero(valid)
    std=sigma(np.diff(flux)[valid[1:]&valid[:-1]&(np.diff(n)==1)])/np.sqrt(2.)
    rows=[]
    for e in slow_epochs.itertuples():
        center=good[np.argmin(abs(t[good]-e.btjd))]
        if abs(t[center]-e.btjd)*86400.>15.:continue
        targets=center+6*np.sign(minutes)*a.LAGS[:,None]+DX[None,:]
        use=np.r_[targets.ravel(),center+DX]
        if use.min()<0 or use.max()>=len(t):continue
        if not (n[use]-n[center]==use-center).all():continue
        # The strict complete-array rule yielded no 20-second windows. Repeat
        # each fit on the intersection of quality-zero points. No imputation.
        primary_idx=center+DX
        pick=int(abs(minutes)//2-a.LAGS[0])
        band=np.arange((pick//a.WIDTH)*a.WIDTH,(pick//a.WIDTH+1)*a.WIDTH)
        masks=valid[primary_idx][None,:]&valid[targets]
        if masks[band].sum(axis=1).min()<43:continue
        delays=np.zeros(len(a.LAGS))
        amps=[]
        for j in band:
            use=masks[j]
            design=X[use]
            signal=flux[primary_idx[use]]
            primary=(signal-design@np.linalg.lstsq(design,signal,rcond=None)[0])/std
            amps.append(np.linalg.norm(primary))
            delays[j]=flux[targets[j,use]]@(primary/amps[-1])/std
        amp=float(np.median(amps))
        rows.append((e,amp,delays))
    return rows

def run():
    base=pd.read_csv("products.csv")
    base=base.loc[base.Name.isin(FOLLOW)&base.fast_url.notna()]
    extra=pd.read_csv("additional_products.csv").dropna(subset=["url","fast_url"])
    if not Path("fast_additional_manifest.csv").exists() or not all((a.CACHE/f"{r.archive_tic}_{r.sector}_20.npz").exists() for r in extra.itertuples()):
        manifest=acquire(extra,cad=20,workers=2)
        manifest.to_csv("fast_additional_manifest.csv",index=False)
    products=pd.concat([base,extra])
    source=pd.concat([pd.read_csv("events.csv"),pd.read_csv("additional_events.csv")],ignore_index=True)
    records=[];out=[];rng=np.random.default_rng(a.SEED+105)
    for name,lags in FOLLOW.items():
        for minutes in lags:
            for half in ["late","new"]:
                found=[]
                keep=(source.name==name)&(source.half==half)
                for prod in products.loc[(products.Name==name)&(products.half==half)].itertuples():
                    rows=source.loc[keep&(source.sector==prod.sector)]
                    found.extend(compute(load(prod,cad=20),rows,minutes))
                if not found:continue
                pick=int(abs(minutes)//2-a.LAGS[0])
                amps=np.array([x[1] for x in found])
                group=np.array([x[0].sector*100000+int(x[0].btjd) for x in found])
                z=np.stack([x[2] for x in found])
                mat=a.matrix(z,amps,group)
                obs=a.score(mat)[pick]
                null=a.random_fixed(mat,pick,rng)
                out.append(dict(name=name,half=half,lag_min=minutes,n=len(found),possible=int(keep.sum()),days=len(mat),
                           score=obs,p_descriptive=a.ptail(null,obs),positive=int((z[:,pick]>0).sum()),median_copy=np.median(z[:,pick]/amps)))
                for epoch,amp,delay in found:
                    records.append(dict(name=name,half=half,sector=epoch.sector,btjd=epoch.btjd,lag_min=minutes,sharp=amp,response=delay[pick],relative_copy=delay[pick]/amp))
    df=pd.DataFrame(out)
    print(df.round(6).to_string(index=False))
    df.to_csv("fast_check.csv",index=False,float_format="%.9g")
    pd.DataFrame(records).to_csv("fast_detail.csv",index=False,float_format="%.12g")
if __name__=="__main__":run()
