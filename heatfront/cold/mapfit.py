"""Empirical Planck screening thresholds at 50 stars and six controls."""
import hashlib

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from forecast import contrast, TG
from mapdata import CACHE, MINUTE, target_positions, vectors

BANDS = (545,353)
THETA = np.arange(8)*np.pi/4
PROBES = np.vstack(([0.,0.],np.stack((np.cos(THETA),np.sin(THETA)),1)))
GRID = np.stack(np.meshgrid(np.arange(-72,73,12),np.arange(-72,73,12)),2).reshape(-1,2)
R = np.linalg.norm(GRID,axis=1)
TRIALS = np.vstack(([0.,0.],GRID[(R>=30)&(R<=75)]))


def pixels():
    sky=maps=None
    for b in BANDS:
        with np.load(CACHE/f"map{b}.npz") as data:
            ids=data["pixel"]
            raw=data["I"]
            print(b,len(ids),hashlib.sha256(raw.astype("<f4").tobytes()).hexdigest())
            if sky is None:
                sky=ids
                maps=np.zeros((len(ids),len(BANDS)))
            else:
                assert np.array_equal(sky,ids)
            dT=1e-4
            fac=1 if b==545 else (contrast(b,TG+dT)-contrast(b,TG-dT))/(2*dT)*1e20
            maps[:,BANDS.index(b)]=raw.astype(float)*fac
    return vectors(sky,11),maps


def patch(sky,maps,center):
    east=np.array([-center[1],center[0],0.])
    east/=np.linalg.norm(east)
    north=np.cross(center,east)
    mu=sky@center
    use=mu>=np.cos(91*MINUTE)
    xy=(sky[use]@np.stack((east,north)).T)/mu[use,None]/MINUTE
    return xy,maps[use]


def fits(xy,data,width=5.,inject=None,trials=TRIALS):
    # Return the linear point amplitudes and the responses to shifted injections.
    var=width**2/(8*np.log(2))
    beam=2*np.pi*var*MINUTE**2
    pts,match=[],[]
    for idx,origin in zip(cKDTree(xy).query_ball_point(trials,12.),trials):
        assert len(idx)>125
        loc=xy[idx]-origin
        plane=np.column_stack((np.ones(len(idx)),loc))
        temp=np.exp(-np.sum((loc[:,None,:]-PROBES[None,:,:])**2,axis=2)/(2*var))
        shape=temp-plane@np.linalg.lstsq(plane,temp,rcond=None)[0]
        weights=(shape/np.sum(shape**2,axis=0)).T
        pts.append(weights@data[idx]*1e6*beam)
        if inject is None:
            match.append(weights@temp)
        else:
            sim=np.exp(-np.sum((loc[:,None,:]-inject[None,:,:])**2,axis=2)/(2*var))
            match.append(weights@sim)
    match=np.stack(match)
    if inject is None:
        np.testing.assert_allclose(np.diagonal(match,axis1=1,axis2=2),1.,atol=1e-12)
    return np.stack(pts),match


def summarize(row,band,pred,pts,response,positive=False,fraction=.75):
    center=max(pts[0])
    blanks=pts[1:].max(axis=1)
    med=np.median(blanks)
    noise=1.4826*np.median(abs(blanks-med))
    upper=max(0.,(max(0.,center) if positive else center)+5*noise)/fraction
    out=dict(name=row["name"],control=row.control,GHz=band,center_Jy=pts[0,0],max_Jy=center,
             blank_median=med,scatter_Jy=noise,blanks=len(blanks),upper_Jy=upper,
             above5=(blanks>5*noise).sum())
    if row.control==2:
        out["catalog_Jy"]=row[f"Jy{band}"]
        out["ratio"]=center/out["catalog_Jy"]
    else:
        for radio in (3,4):
            floor=pred.loc[row["name"],f"S{band}_{radio}"]
            injected=pts[1:,:,None] + fraction*floor*response[1:]
            recovered=injected.max(axis=1)>5*noise
            out[f"floor{radio}"]=floor
            out[f"recovery{radio}"]=recovered.mean()
            out[f"offset{radio}"]=recovered[:,1:].mean()
            out[f"flag{radio}"]=(upper<floor and recovered.mean()>=.95)
    return out


def run(width=5.,name="map_fits.csv"):
    cfg,centers=target_positions()
    pred=pd.read_csv("forecast.csv").set_index("name")
    sky,maps=pixels()
    result=[]
    for (_,row),center in zip(cfg.iterrows(),centers):
        xy,data=patch(sky,maps,center)
        pts,response=fits(xy,data,width=width)
        for k,b in enumerate(BANDS):
            result.append(summarize(row,b,pred,pts[:,:,k],response))
    tab=pd.DataFrame(result)
    tab.to_csv(name,index=False,float_format="%.8g")
    select=tab[tab.control==0]
    print(select[(select.name=="G 249-36")|(select.max_Jy>5*select.scatter_Jy)].to_string(index=False))
    print(tab[tab.control>0].to_string(index=False))
    for f in ["flag3","flag4"]:
        test=select.groupby("name")[f].all()
        print(f,select[f].astype(int).groupby(select.GHz).sum().to_dict(),"both",test.sum())
        print("unresolved",list(test.index[~test]))


if __name__=="__main__":
    run()
