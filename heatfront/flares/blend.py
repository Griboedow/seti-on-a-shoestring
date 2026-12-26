"""Invert Gaussian aperture centroids and check for a common sky displacement."""
import itertools
from math import pi

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import roots_legendre

from double import measures, estimate
from extract import CACHE, PROJECT
from positions import load, path


def setup(mask,n):
    # A model assigns each captured photon to its pixel center.
    u,w = roots_legendre(n)
    dx,dy = np.meshgrid(u/2,u/2)
    positions = np.repeat(mask,n*n,axis=0)
    samples = positions + np.tile(np.stack([dx.ravel(),dy.ravel()],axis=1),(len(mask),1))
    weights = np.tile(np.outer(w,w).ravel()/4,len(mask))
    return samples,positions,weights


def model(points,quad,inverse,normal):
    samples,positions,weights=quad
    diff = samples[None,:,:]-points[:,None,:]
    grad = np.matmul(diff,inverse)
    logp = -.5*np.sum(diff*grad,axis=-1)
    p = normal[:,None] * np.exp(logp) * weights
    total = p.sum(axis=1)
    rel = p/total[:,None]
    centroid = rel@positions
    derivative = np.matmul(np.transpose((positions-centroid[:,None,:])*rel[:,:,None],(0,2,1)),grad)
    return total,centroid,derivative


def invert(target,quad,inverse,normal):
    points=np.broadcast_to(target,(len(inverse),2)).copy()
    for _ in range(10):
        total,centroid,J = model(points,quad,inverse,normal)
        if np.max(abs(centroid-target))<1e-10:
            break
        step = np.linalg.solve(J,(centroid-target)[:,:,None]).squeeze(2)
        points = np.clip(points - np.clip(step,-1,1),-5,5)
    total,centroid,J = model(points,quad,inverse,normal)
    ok = np.linalg.norm(centroid-target,axis=1)<1e-7
    return points,total,ok


def parameters():
    combinations=[]
    for width,ratio in itertools.product(np.arange(8,29)/20,(1.,1.25,1.5)):
        for angle in (range(0,180,15) if ratio>1 else [0]):
            theta = np.deg2rad(angle)
            mat = np.array([[np.cos(theta),np.sin(theta)],[-np.sin(theta),np.cos(theta)]])
            inverse=mat.T @ np.diag([ratio,1/ratio]) @ mat/width**2
            combinations.append((inverse,1/(2*pi*width**2)))
    return np.stack([r[0] for r in combinations]),np.array([r[1] for r in combinations])


def inputs(sector):
    t,data,center,mask = load(sector)
    visit=pd.read_csv(CACHE/f"s{sector}.csv")
    events=visit[visit.main|visit.strict|visit.neg]
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    _,second,_=estimate(measures(t,data,center,clock,events.time,True).sum(axis=0))
    table=pd.read_csv("later_axes.csv" if sector==20 else "axes.csv")
    dx=table.query("sector==@sector and signal=='pooled'")[["col","row"]].values[0]
    scale=WCS(fits.getheader(path(sector),2),naxis=2).celestial.pixel_scale_matrix*3600
    return mask,second,dx,scale,float(fits.getheader(path(sector),1)["FLFRCSAP"])


def check(sector,n,perturb):
    mask,second,dx,scale,target=inputs(sector)
    inverse,normal=parameters()
    quad=setup(mask,n)
    first,weight,success=invert(second,quad,inverse,normal)
    selections=(np.linalg.norm(first,axis=1)<=.5)&(abs(weight-target)<=.1)
    shifts = np.array(list(itertools.product((-.03,0.,.03),repeat=2))) if perturb else np.zeros((1,2))
    bounds = []
    for shift in shifts:
        other,_,ok=invert(second+dx+shift,quad,inverse,normal)
        observed = (other-first)@scale.T
        bounds.append(np.column_stack((observed,success&ok,selections)))
    bounds=np.concatenate(bounds,axis=0)
    for scenario in ("nominal","all"):
        mask=(bounds[:,2]==1)&((bounds[:,3]==1)|(scenario=="all"))
        p=bounds[mask,:2]
        yield dict(sector=sector,order=n,perturbed=perturb,cuts=scenario,
                   fits=len(p),possible=len(bounds),east_min=p[:,0].min(),east_max=p[:,0].max(),
                   north_min=p[:,1].min(),north_max=p[:,1].max())


if __name__=="__main__":
    rows=[]
    for s in (19,20,60):
        for order,perturbed in [(5,False),(8,False),(5,True)]:
            rows.extend(check(s,order,perturbed))
    df=pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv("blend.csv",index=False,float_format="%.8g")
