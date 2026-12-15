"""Descriptive coverage of the fixed conditional windows, including all subpeaks."""
import json
import numpy as np
import pandas as pd
from scipy.special import ndtr
from numpy.lib.stride_tricks import sliding_window_view
from archive import ROOT,load
from detect import valid,floors,search
from inference import data

STEP=120./86400.


def support(d,good,m,t,sigma):
    n=18+m
    half=n//2
    ok=sliding_window_view(good,n).all(axis=1)
    ok&=(d['cad'][n-1:]-d['cad'][:-n+1]==n-1)
    tp=d['time'][half:-half][ok]
    centres=np.flatnonzero(ok)+half
    left=(.5*(d['time'][centres-1]+tp)-t)/sigma
    right=(.5*(d['time'][centres+1]+tp)-t)/sigma
    probability=np.sum(ndtr(right)-ndtr(left))
    near=np.sum(np.abs(tp-t)<=2*sigma)
    return {f'good_centres_{m}':int(near),f'covered_probability_{m}':float(probability),
            f'nearest_centre_min_{m}':float(np.min(np.abs(tp-t))*1440.) if len(tp) else np.nan}


def main():
    x=pd.read_csv(ROOT/'conditional.csv')
    h=data('holdout')
    q=x.merge(h[['source_id','sector','usable']],on=['source_id','sector'])
    q=q[q.pos_nominated&q.usable].copy()
    out=[]
    for r in q.itertuples():
        d=load(r.TICID,r.sector)
        ok=valid(d,r.start,r.end)
        noise=floors(d,ok)
        hits=search(d,ok,noise,signs=(1,))[1]
        scores=hits[:,2]
        t=r.pos_prediction
        sd=r.pred_sigma_d
        z=(d['time'][hits[:,0].astype(int)]-t)/sd
        inside=(abs(z)<=2.)
        high=(scores>=8.)
        local=scores[inside]
        record=dict(TICID=r.TICID,sector=r.sector,burst_B=r.grb_burst,burst_A=r.A_grb_burst,
                    A_score=r.A_pos_score,predicted=t,error_minutes=sd*1440,
                    strongest_any_inside=float(local.max()) if len(local) else 0.,
                    closest_high_z=float(np.min(abs(z[high]))) if high.any() else np.nan,
                    n_high_any_inside=int((inside&high).sum()))
        for m in (3,5):record.update(support(d,ok,m,t,sd))
        out.append(record)
    y=pd.DataFrame(out)
    y.to_csv(ROOT/'window_coverage.csv',index=False,float_format='%.12g')
    print(y[['covered_probability_3','good_centres_3','strongest_any_inside']].describe())
    print(y[y.A_score>=8].round(4).to_string(index=False))
    print(y.nlargest(3,'strongest_any_inside').round(4).to_string(index=False))
    a=data('discovery');a=a[a.usable].copy()
    a['in_window']=(abs(a.pos_time-a.tc)<=2*a.sigma_d)
    a['strong']=(a.pos_score>=8)
    a['red']=a.bp_rp>=2.
    agg=a.groupby(['strong','in_window']).agg(n=('TICID','size'),red=('red','sum'),median_colour=('bp_rp','median'))
    agg.to_csv(ROOT/'colour_check.csv')
    print(agg)


if __name__=='__main__':main()
