"""Resolve each usable Kepler-27 contrast into individual directed cadence weights."""
import json
import numpy as np
import pandas as pd
from orbit import DIRS,CAT,load,manifest,weights,terms,survey,write,SCR

KIC = 5792202


def controls(t,f,ids,p1,p2):
    schedules = []
    count = np.zeros(len(ids))
    for dp in (-p1,p1):
        for dq in (-p2,p2):
            dates = t[ids,None]+np.array([dp,dq,dp+dq])
            j = np.searchsorted(t,dates,side="right")
            ok = (j>0)&(j<len(t))
            j = np.clip(j,1,len(t)-1)
            dt = t[j]-t[j-1]
            ok &= (dt<=survey.CADENCE*1.1)&np.isfinite(f[j])&np.isfinite(f[j-1])
            ok = np.all(ok,axis=1)
            beta = (dates-t[j-1])/dt
            schedules.append((ok,j,beta))
            count += ok
    assert (count>0).all()
    return count,schedules


def extract(split):
    row = DIRS[KIC]
    p1,p2 = [CAT.loc[k].koi_period for k in (row.src,row.dst)]
    first = {m["quarter"]:m["cadence_first"] for m in json.loads(manifest(KIC,split).read_text())}
    episodes = []
    total = np.zeros(4)
    for q in load(KIC,split):
        t = q.t
        w = weights(q)
        f,_ = survey.residual(q)
        c = terms(q,row,f)
        which = np.flatnonzero((w>0)&np.isfinite(c[0]))
        if not len(which):
            continue
        for ids in np.split(which,np.flatnonzero(np.diff(t[which])>=.25)+1):
            count,schedules = controls(t,f,ids,p1,p2)
            coef = np.zeros((4,len(t)))
            coef[0,ids] = w[ids]
            for ok,j,beta in schedules:
                for a in range(3):
                    wc = w[ids[ok]]/count[ok]
                    np.add.at(coef[a+1],j[ok,a],wc*beta[ok,a])
                    np.add.at(coef[a+1],j[ok,a]-1,wc*(1-beta[ok,a]))
            active = (coef>0).any(axis=0)
            assert np.isfinite(f[active]).all()
            measured = coef[:,active]@f[active]
            assert np.allclose(measured,c[:,ids]@w[ids],atol=1.e-10,rtol=0.)
            total += measured
            h = np.array([1.,-1.,-1.,1.])@coef
            assert np.allclose(coef.sum(axis=1),w[ids].sum())
            assert abs(h@t)<1.e-8
            i = np.flatnonzero(active)
            episodes.append(pd.DataFrame(dict(kic=KIC,split=split,quarter=q.number,episode=len(episodes)+1,
                      index0=i,cadenceno=i+first[q.number],bkjd=t[i],direct=coef[0,i],first=coef[1,i],
                      second=coef[2,i],both=coef[3,i],contrast=h[i])))
    score = json.loads((SCR/f"trial_{KIC}_{split}.json").read_text())["primary"][0]
    assert np.allclose(total,[score[x] for x in ["direct","first","second","both"]],atol=1.e-8,rtol=0.)
    assert len(episodes)==score["episodes"]
    return pd.concat(episodes)


if __name__=="__main__":
    table = pd.concat([extract(s) for s in ("early","late")])
    write(table,"k27_coefficients.csv")
    print(table.query("direct>0").groupby(["split","episode"]).agg(
        quarter=("quarter","min"),start=("bkjd","min"),end=("bkjd","max"),
        cadence0=("cadenceno","min"),cadence1=("cadenceno","max")).to_string())
