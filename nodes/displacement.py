"""Which eccentricity component moves a predicted beam past the observer?"""
import numpy as np
import pandas as pd
from response import CAT, PRED, Response, THETA, write, beam
from scenarios import phase, kepler
from support import track


def weighted_median(values,mass):
    i = np.argsort(values)
    return values[i[np.searchsorted(np.cumsum(mass[i]),mass.sum()/2)]]


def sensitivity(r):
    planets = [CAT.loc[k] for k in (r.row.src,r.row.dst)]
    reference = [track(r.data.t.values,p) for p in planets]
    a,b = reference
    width = (b[...,2]-a[...,2])*np.tan(THETA)
    ra,rb = [p.r_R for p in planets]
    on = beam(a[:,:,None,:],b[:,:,None,:],ra,rb).astype(bool)&(r.direct[:,None]>0)
    weights = np.broadcast_to(r.direct[:,None],width.shape)[on]
    assert np.allclose((on.mean(axis=1)*r.direct).sum(),1.)
    result = []
    curves = []
    grid = np.arange(-100,101)*.001
    for j,p in enumerate(planets):
        ph = phase(r.t,p,False)
        ci = p.koi_impact/p.a_R
        for component,om in [("ecos",0.),("esin",np.pi/2)]:
            # Leading, edge-on sky displacement per unit component. At a
            # fixed transit clock x/a = sin(phi) + (1-cos(phi))^2 e cos(omega)
            #                          + sin(phi) cos(phi) e sin(omega).
            approx = p.a_R*((1-np.cos(ph))**2 if om==0. else np.sin(ph)*np.cos(ph))
            h = 1.e-6
            exact = (kepler(p.a_R,ci,ph,h,om)[0]-kepler(p.a_R,ci,ph,h,om+np.pi)[0])/(2*h)
            edge = (kepler(p.a_R,0.,ph,h,om)[0]-kepler(p.a_R,0.,ph,h,om+np.pi)[0])/(2*h)
            error = np.max(abs(approx-edge))/p.a_R
            assert error<1.e-6
            impact = weighted_median(abs(exact[on])*.01/width[on],weights)
            resp = []
            for i in range(0,len(grid),16):
                e = grid[i:i+16,None,None]
                omega = np.where(e<0,om+np.pi,om)
                pos = np.stack(kepler(p.a_R,ci,ph,abs(e),omega),axis=-1)
                # Changes that remove the transit cannot be used to set a width.
                xa,ya,_ = kepler(p.a_R,ci,0.,abs(e),omega)
                visible = (np.hypot(xa,ya)<1+p.r_R).ravel()
                trial = reference.copy()
                trial[j] = pos
                w = beam(*trial,ra,rb)
                resp.append(np.where(visible,w@r.h,np.nan))
            y = np.concatenate(resp)
            assert abs(y[100]-1.)<1.e-9
            def limit(direction):
                idx = np.arange(100,201) if direction>0 else np.arange(100,-1,-1)
                bad = np.flatnonzero(~(y[idx]>=.5))
                if not len(bad) or np.isnan(y[idx[bad[0]]]):
                    return np.nan
                return grid[idx[bad[0]]]
            labels = dict(kic=r.row.kic,source=r.row.source,receiver=r.row.receiver,
                          body="source" if j==0 else "receiver",component=component)
            result.append(dict(**labels,median_cone_widths_per_percent=impact,edge_derivative_error=error,
                               first_below_half_minus=limit(-1),first_below_half_plus=limit(1)))
            curves.append(pd.DataFrame(dict(**labels,element=grid,response=y)))
    return result,curves


def main():
    rows,curves = [],[]
    for row in PRED.itertuples():
        s,c = sensitivity(Response(row))
        rows.extend(s)
        curves.extend(c)
    write(pd.DataFrame(rows),"eccentricity_limits.csv")
    write(pd.concat(curves)[["kic","body","component","element","response"]],"eccentricity_curves.csv",fmt="%.8g")


if __name__=="__main__":
    main()
