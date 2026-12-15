"""Separate apsidal direction and eccentricity sensitivity in the top two pairs."""
import numpy as np
import pandas as pd
from response import CAT, PRED, Response, THETA, write
from fits import CATALOG
from scenarios import kepler


def design(r):
    for k in (r.row.src,r.row.dst):
        p = CAT.loc[k]
        if r.row.kic==6850504:
            name = "Bonomo et al. 2023"
            v = CATALOG.loc[(p.kepler_name,name)]
            phase = (r.t-(v.pl_tranmid-2454833))*2*np.pi/v.pl_orbper
            yield p.a_R,np.cos(np.deg2rad(v.pl_orbincl)),phase,p.r_R,v.pl_orbeccen
        else:
            phase = (r.t-p.koi_time0bk)*2*np.pi/p.koi_period
            yield p.a_R,p.koi_impact/p.a_R,phase,p.r_R,.02


def tracks(spec,e,count):
    a,ci,u,radius,_ = spec
    n = count if e>0 else 1
    omega = (np.arange(n)+.5)*2*np.pi/n
    return kepler(a,ci,u,e,omega[:,None,None])


def run(r,params,ea,eb,n):
    a,b = params
    xa,ya,za = tracks(a,ea,n)
    xb,yb,zb = tracks(b,eb,n)
    ok1 = xa*xa+ya*ya>(1+a[3])**2
    ok2 = xb*xb+yb*yb>(1+b[3])**2
    for side in (1,-1):
        pieces = []
        for i in range(len(xa)):
            dz = zb-za[i]
            sep2 = (xa[i]-xb)**2+(ya[i]-side*yb)**2
            mask = ok1[i]&ok2&(dz>0)&(sep2>b[3]**2)&(sep2<(dz*np.tan(THETA))**2)
            pieces.append(mask.mean(axis=-1)@r.h)
        x = np.concatenate(pieces)
        yield dict(kic=r.row.kic,source=r.row.source,receiver=r.row.receiver,
                   eccentric_source=ea,eccentric_receiver=eb,relative_sign=side,
                   angular_grid=n,samples=len(x),p_half=np.mean(x>=.5),
                   r16=np.quantile(x,.16),r50=np.median(x),r84=np.quantile(x,.84),
                   minimum=x.min(),maximum=x.max())


def main():
    out = []
    for row in PRED.itertuples():
        if row.kic not in (6541920,6850504):
            continue
        r = Response(row)
        params = list(design(r))
        cap1,cap2 = [p[-1] for p in params]
        cases = [(v,v) for v in (0.,.005,.01,.02,.04)]
        cases += [(cap1,0.),(0.,cap2)]
        if (cap1,cap2) not in cases:
            cases.append((cap1,cap2))
        for ea,eb in cases:
            for n in (36,72):
                out.extend(run(r,params,ea,eb,n))
    write(pd.DataFrame(out),"apsides.csv")


if __name__=="__main__":
    main()
