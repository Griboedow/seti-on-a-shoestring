"""Sparse coefficients for the frozen Q0–8 four-time score. No flux scores."""
import json
import numpy as np
import pandas as pd
from sources import ROOT, PRED, PLANETS

CADENCE = 29.4244/1440
SUB = CADENCE*((np.arange(9)+.5)/9-.5)
RELAY = ROOT.parent/"relay"
MASK = pd.read_csv(RELAY/"mask.csv")


def support(kic):
    folder = RELAY/"scratch"/str(kic)
    files = json.loads((folder/"early.json").read_text())
    for item in files:
        q = int(item["quarter"])
        assert 0<=q<=8 and int(item["kic"])==kic
        with np.load(folder/f"q{q:02d}.npz") as f:
            i = f["CADENCENO"]-f["CADENCENO"][0]
            span = int(i[-1])+1
            keep = np.isfinite(f["TIME"])
            if keep.sum()<16:
                continue
            grid = np.arange(span)
            t = grid*CADENCE+np.interp(grid,i[keep],f["TIME"][keep]-i[keep]*CADENCE)
            good = np.zeros(span,bool)
            good[i] = (keep&(f["SAP_QUALITY"]==0)&np.isfinite(f["SAP_FLUX"])&
                       np.isfinite(f["PDCSAP_FLUX"]))
        for p in MASK[MASK.kepid==kic].itertuples():
            d = abs((t-p.koi_time0bk+p.koi_period/2)%p.koi_period-p.koi_period/2)
            good &= d>p.koi_duration/24+CADENCE
        enough = np.convolve(good.astype(float),np.ones(49),mode="same")>=7
        yield q,t,good&enough


def track(t,p):
    u = (t[:,None]+SUB-p.koi_time0bk)*2*np.pi/p.koi_period
    return np.stack((p.a_R*np.sin(u),p.koi_impact*np.cos(u),
                     np.sqrt(p.a_R**2-p.koi_impact**2)*np.cos(u)),axis=-1)


def beam(a,b,ra,rb):
    x,y,z = np.moveaxis(a-b,-1,0)
    return (((a[...,0]**2+a[...,1]**2)>(1+ra)**2)&
            ((b[...,0]**2+b[...,1]**2)>(1+rb)**2)&(z<0)&
            (x*x+y*y>rb**2)&(x*x+y*y<(z*np.tan(np.pi/90))**2)).mean(axis=-1)


def stencil(t,good,w,p,q):
    # Evaluate the transpose of the actual interpolation operator.
    ids = np.flatnonzero(good&(w>0))
    data = []
    count = np.zeros(len(ids))
    for u in (-p,p):
        for v in (-q,q):
            a = t[ids,None]+np.array([u,v,u+v])
            j = np.searchsorted(t,a,side="right")
            ok = (j>0)&(j<len(t))
            j = np.clip(j,1,len(t)-1)
            dt = t[j]-t[j-1]
            ok &= good[j-1]&good[j]&(dt<=1.1*CADENCE)
            ok = np.all(ok,axis=1)
            count += ok
            data.append((ok,j[ok],((a-t[j-1])/dt)[ok]))
    direct = np.zeros(len(t))
    direct[ids[count>0]] = w[ids[count>0]]
    h = direct.copy()
    for ok,j,alpha in data:
        weight = (w[ids[ok]]/count[ok])[:,None]*np.array([-1.,-1.,1.])
        np.add.at(h,j,weight*alpha)
        np.add.at(h,j-1,weight*(1-alpha))
    assert abs(h.sum())<1.e-7 and abs(h@t)<1.e-6
    return h,direct


def main():
    planet = PLANETS.set_index("kepoi_name")
    pieces = []
    starts = []
    for row in PRED.itertuples():
        a,b = planet.loc[row.src],planet.loc[row.dst]
        direct = []
        weight = 0.
        for q,t,good in support(row.kic):
            starts.append(dict(kic=row.kic,q=q,start=t[0],end=t[-1]))
            w = beam(track(t,a),track(t,b),a.r_R,b.r_R)
            h,d = stencil(t,good,w,a.koi_period,b.koi_period)
            mask = (h!=0)|(d!=0)
            pieces.append(pd.DataFrame(dict(kic=row.kic,q=q,t=t[mask],w=w[mask],d=d[mask],h=h[mask])))
            weight += d@w
            direct.extend(t[d>0])
        assert abs(weight-row.weight2)<1e-6
        assert np.sum(np.diff(direct)>=.25)+1==row.episodes
        print(row.kic,len(direct),round(weight,3))
    out = pd.concat(pieces,ignore_index=True)
    pd.DataFrame(starts).to_csv(ROOT/"quarters.csv",index=False,float_format="%.16g",lineterminator="\n")
    out.to_csv(ROOT/"support.csv.gz",index=False,float_format="%.16g",lineterminator="\n",
               compression=dict(method="gzip",mtime=0))


if __name__=="__main__":
    main()
