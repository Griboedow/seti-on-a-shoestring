"""Frozen WISE predictions tested on archived SPHEREx log photometry."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
LABELS=["orbit","seasonal"]
LEVELS=[.0062,.057]
DRAWS=2048


def load():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query(
        "mode=='joint' and band=='rv' and not elliptic").iloc[0]
    start=pd.read_csv(PROJECT/"floor/target.csv").sort_values("mjd").iloc[0]
    turns=(start.mjd-(clock.epoch-2400000.5))/clock.period
    bjd=clock.epoch+(np.rint(turns-start.phase)+start.phase)*clock.period
    assert abs(bjd-2400000.5-start.mjd)<.01
    trial=pd.read_csv(PROJECT/"pair/clock/clocks.csv")
    trial=trial.query("family=='orbit' or (family=='annual' and offset==-2)")
    freq=1/clock.period-np.array([0.,2./365.25])
    np.testing.assert_allclose(freq,trial.frequency,atol=1.e-11,rtol=0.)
    d=pd.read_csv(PROJECT/"binary/phase_inputs.csv")
    assert d.key.is_unique
    for name,f,p in zip(LABELS,freq,trial.peak_rad):
        d[name]=np.cos(2*np.pi*(d.bjd-bjd)*f-p)
    return d


def select(det,mode):
    chosen=[]
    for _,g in det.groupby(["season","channel"]):
        if len(g)<2:
            continue
        if mode=="channel":
            chosen.append(list(g.index))
            continue
        candidates=sorted((abs(g.wave[i]-g.wave[j]),i,j) for i,j in combinations(g.index,2))
        used=set()
        for gap,i,j in candidates:
            if gap<=.005 and not {i,j}&used:
                chosen.append([i,j])
                used.update([i,j])
    d=pd.concat([det.loc[keys].assign(cell=i) for i,keys in enumerate(chosen)])
    return d.sort_values("bjd").reset_index(drop=True)


def projector(d,keep):
    z=pd.get_dummies(d.cell,dtype=float).to_numpy()*keep[:,None]
    return np.diag(keep.astype(float))-(z/np.maximum(z.sum(axis=0),1))@z.T


def test(d,mode,amp,out):
    base=dict(det=d.det.iloc[0],mode=mode,amplitude=amp)
    visit=d.visit.to_numpy()
    seasons=d.season.to_numpy()
    cell=d.cell.to_numpy()
    ids,j=np.unique(visit,return_inverse=True)
    masks=[np.ones(len(d),bool)]+[seasons==k for k in range(3)]+[visit!=k for k in ids]
    project=np.array([projector(d,mask) for mask in masks])
    df=np.rint(np.trace(project,axis1=1,axis2=2)).astype(int)
    eligible=df[0]>=10 and sum(df[1:4]>0)>=2
    raw=np.log1p(amp*d[LABELS].to_numpy())
    tpl=project@raw
    power=(tpl**2).sum(axis=1)
    for k,season in enumerate(["all",0,1,2]):
        mask=masks[k]
        retained=power[k]/np.maximum((raw[mask]**2).sum(axis=0),1e-18)
        out["coverage"].append(dict(**base,season=season,n=mask.sum(),
            cells=len(set(cell[mask])),visits=len(set(visit[mask])),df=df[k],
            orbit_power=power[k,0],seasonal_power=power[k,1],
            orbit_fraction=retained[0],seasonal_fraction=retained[1],
            separation_power=np.sum((tpl[k,:,0]-tpl[k,:,1])**2),
            rms_difference=np.sqrt(np.mean((tpl[k,mask,0]-tpl[k,mask,1])**2)) if mask.any() else np.nan))
    assert not eligible or df[4:].min()>=10
    sign=np.random.default_rng(1817).choice([-1.,1.],size=(len(ids),DRAWS))[j]
    for name,flux in [("star",d.star_mJy),("west",d.west_mJy),("ratio",d.star_mJy/d.west_mJy)]:
        assert (flux>0).all()
        desc=dict(**base,source=name)
        y=project[0]@np.log(flux.to_numpy())
        wild=project[0]@(sign*y[:,None])
        trials=np.column_stack([y,wild,wild+tpl[0,:,0,None],wild+tpl[0,:,1,None]])
        # Each template is already projected for the corresponding season or omission.
        # Its scalar product with y is unchanged by projecting y in the same way.
        scores=2*tpl.transpose(0,2,1)@trials-power[:,:,None]
        assert np.allclose(scores[0],scores[1:4].sum(axis=0))
        for i,label in enumerate(LABELS):
            key=dict(**desc,clock=label)
            advantage=scores[:,i]-np.maximum(0,scores[:,1-i])
            npositive=(scores[1:4,i]>0).sum(axis=0)
            full=(advantage[0]>0)&(npositive>=2)&(advantage[4:].min(axis=0)>0)
            own,rival=(slice(1+DRAWS*(k+1),1+DRAWS*(k+2)) for k in [i,1-i])
            count=[int(full[k].sum()) for k in (slice(1,DRAWS+1),own,rival)]
            qualified=count[1]>=.8*DRAWS and max(count[0],count[2])<=.05*DRAWS
            for k,season in enumerate(["all",0,1,2]):
                out["scores"].append(dict(**key,season=season,sse_zero=np.sum((project[k]@y)**2),
                                           improvement=scores[k,i,0]))
            if not eligible:
                continue
            for k,omit in enumerate(ids,4):
                out["deletions"].append(dict(**key,omit=omit,df=df[k],
                    improvement=scores[k,i,0],margin=advantage[k,0]))
            out["results"].append(dict(**key,df=df[0],improvement=scores[0,i,0],
                positive_seasons=npositive[0],winning_deletions=(advantage[4:,0]>0).sum(),
                deletions=len(ids),min_margin=advantage[4:,0].min(),observed=full[0],
                scale=y@tpl[0,:,i]/power[0,i],draws=DRAWS,null=count[0],own=count[1],
                rival=count[2],sensitive=qualified,passes=qualified and full[0]))


if __name__=="__main__":
    all_data=load()
    out={name:[] for name in ["coverage","scores","results","deletions"]}
    rows=[]
    for detector in [6,5]:
        data=all_data[all_data.det==detector]
        for mode in ["channel","tight"]:
            selected=select(data,mode)
            print(detector,mode,len(data),len(selected),selected.cell.nunique(),selected.visit.nunique())
            rows.append(selected[["key","season","visit","det","channel","wave","cell",*LABELS]].assign(mode=mode))
            for amp in LEVELS:
                test(selected,mode,amp,out)
    pd.concat(rows).to_csv(HERE/"templates.csv",index=False,float_format="%.15g")
    for name,table in out.items():
        pd.DataFrame(table).to_csv(HERE/f"{name}.csv",index=False,float_format="%.15g")
