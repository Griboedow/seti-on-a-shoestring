"""One stellar luminosity with two patch types across all visits."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from mixture import fit,spectrum,SINI,K,T


def disk(u,cover):
    # Observer-centered Gauss-Legendre quadrature in mu, uniform in azimuth.
    x,wt=np.polynomial.legendre.leggauss(16)
    mu=(1+x)/2
    phi=np.arange(48)*np.pi/24
    los=np.stack((SINI*np.cos(phi),SINI*np.sin(phi),np.full_like(phi,np.sqrt(1-SINI**2))),1)
    one=np.stack((-np.sin(phi),np.cos(phi),np.zeros_like(phi)),1)
    two=np.cross(los,one)
    surface=(mu[None,:,None,None]*los[:,None,None,:]+np.sqrt(1-mu**2)[None,:,None,None]*
              (one[:,None,None,:]*np.cos(phi)[None,None,:,None]+two[:,None,None,:]*np.sin(phi)[None,None,:,None]))
    coverage=surface[:,:,:,:2]@u.T+cover
    if np.min(coverage)<-1e-8 or np.max(coverage.sum(axis=3))>1+1e-8:
        raise ValueError("unphysical coverage")
    disk=np.einsum("m,pmk->pk",mu*wt,coverage.mean(axis=2))
    basis=np.column_stack((np.ones(len(phi)),np.cos(phi),np.sin(phi)))
    coefficients=np.linalg.lstsq(basis,disk,rcond=None)[0]
    return np.max(abs(coefficients-np.vstack((cover,K*u.T))))


def run():
    data=pd.read_csv("quadratures.csv").query('case=="main" and channel=="along"')
    ast=pd.read_csv("astrometry.csv").query('channel=="along"').set_index("sector")
    grid=spectrum()
    all_rows=[]
    for mode in ("fixed","spotted"):
        for fl in (8000,12000):
            def vectors(cover):
                rows=[fit(r,ast.loc[r.sector],fl,mode,grid,common=cover) for r in data.itertuples()]
                vec=np.stack([[[a["cx2600"],a["sy2600"]],[a["cx3000"],a["sy3000"]]] for a in rows])
                return rows,vec
            def objective(cover):
                return np.max(np.linalg.norm(vectors(cover)[1],axis=2),axis=0)-cover
            res=least_squares(objective,[.1,.3],bounds=(0.,.9),ftol=1e-14,gtol=1e-14,xtol=1e-14)
            cover=res.x
            assert np.max(abs(objective(cover)))<1e-8
            rows,vec=vectors(cover)
            for record,u in zip(rows,vec):
                if record["feasible"]:
                    record["disk_error"]=disk(u,cover)
                    assert record["disk_error"]<1e-10
                record["T_eff"]=((1-cover.sum())*T**4+cover@np.array([2600.,3000.])**4)**.25
                record["radius_equiv"]=.29*(3220/record["T_eff"])**2
                all_rows.append(record)
    tab=pd.DataFrame(all_rows)
    print(tab.groupby(["mode","flare"])[["feasible","cover2600","cover3000","mean_cover","max_cover",
                                       "reduction","T_eff","radius_equiv","disk_error"]].max().to_string())
    tab.to_csv("common.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    run()
