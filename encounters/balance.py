"""Descriptive balance and kinematic scales of the final arms."""
import numpy as np
import pandas as pd
from evaluate import load
from astrometry import HERE
from design import blocks

def run():
    d,w,p=load()
    p=p.loc[np.isfinite(w.colour.to_numpy()[p[['i','j']]]).all(axis=1)].reset_index(drop=True)
    age=d.lsr.to_numpy()
    idx=p[['i','j']].to_numpy()
    gs=blocks(d,p)
    past=p.t.to_numpy()<0
    values={'|time| (kyr)':abs(p.t),'impact (pc)':p.b,'speed (km/s)':p.v,
            'angular separation (deg)':p.angle,'time sd (kyr)':p.time_sd,
            'impact sd (pc)':p.impact_sd,'age proxy min LSR speed (km/s)':age[idx].min(axis=1),
            'intercept speed (km/s)':np.hypot(p.v,p.b/abs(p.t)/.001022712165)}
    for c in ('bp_rp','cmd','dist','ecl_lat','b','lsr','proxy'):
        z=d[c].to_numpy()[idx]
        if c in ['b','ecl_lat']:z=abs(z)
        values['mean '+c]=z.mean(axis=1)
    values['mean W3 catalogue uncertainty']=w.w3mpro_error.to_numpy()[idx].mean(axis=1)
    output=[]
    for label,val in values.items():
        v=np.asarray(val)
        expected=sum(v[g].mean()*past[g].sum() for g in gs)
        residual=v[past].sum()-expected
        smd=residual*(1/past.sum()+1/(~past).sum())/v.std()
        output.append(dict(variable=label,mean_past=v[past].mean(),mean_future=v[~past].mean(),
                           median=np.median(v),p05=np.quantile(v,.05),p95=np.quantile(v,.95),
                           standardized_difference_after_blocks=smd))
    out=pd.DataFrame(output)
    print(out.round(4).to_string(index=False))
    out.to_csv(HERE/'balance.csv',float_format='%.8g',index=False,lineterminator='\n')

if __name__=='__main__':run()
