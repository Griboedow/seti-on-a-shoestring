"""Measure the positive coadd discrepancy at previously selected TESS flare peaks."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'quality512'))
from fetch import targets,local
from measure import Series
from audit import tables


def scatter(x):
    return 1.4826*np.median(abs(x-np.median(x)))


def paired(a,b):
    f,s = Series(a),Series(b)
    cad = 6*s.cad[:,None]+np.arange(6)
    idx,ok = f.ix(cad)
    offset = f.time[idx]-s.time[:,None]-np.arange(-50.,51.,20.)
    use = ok.all(axis=1)&s.ok&(abs(offset).max(axis=1)<=2.)
    valid = use&(s.q==0)&(f.q[idx]==0).all(axis=1)
    means = f.flux[idx].mean(axis=1)
    rate = np.median(means[valid]/s.flux[valid])
    residual = means-s.flux*rate
    sigma = scatter(residual[valid])
    assert rate>0 and sigma>0 and valid.sum()>1000
    return f,s,idx,use,means,rate,residual,sigma


def local_estimate(s,i,use,means,residual):
    delta = abs(s.cad-s.cad[i])
    ref = use&(delta>=2)&(delta<=30)
    if ref.sum()<12:
        return None
    base = np.median(means[ref])
    signal = means[i]-base
    diff = residual[i]-np.median(residual[ref])
    return base,signal,diff,int(ref.sum())


def decision(x,sigma,peak):
    return int(x>=max(5*sigma,.15*peak))-int(-x>=max(5*sigma,.15*peak))


def run():
    data = tables('peaks').query('sign==1 and supported==1')
    cover,rows,shifts = [],[],[]
    for phase,a,b in targets():
        meta = dict(stage=phase,tic=a.archive_tic,sector=a.sector)
        observed = data[(data.tic==a.archive_tic)&(data.sector==a.sector)]
        if not np.array_equal(fits.getdata(local(a),2)&2,fits.getdata(local(b),2)&2):
            cover.append(dict(**meta,status='mask',peaks=len(observed),kept=0))
            continue
        f,s,idx,use,avg,gain,R,noise = paired(a,b)
        accepted = 0
        for e in observed.itertuples():
            i,ok = s.ix(e.cadence)
            assert ok and use[i]
            w = local_estimate(s,i,use,avg,R)
            if w is None or w[1]<8*noise:
                continue
            accepted += 1
            base,amp,loss,n = w
            event = dict(**meta,cadence=e.cadence)
            row = dict(**event,quality=e.quality,fast_flags=int(e.fast_flagged),
                       background=e.zb,centroid=e.centroid,ref=n,base=base,amplitude=amp/base,
                       fraction=loss/amp,noise=noise/base,missing=loss/base,z=loss/noise,
                       sign=decision(loss,noise,amp))
            row.update({f'sample{k}':v/base-1 for k,v in enumerate(f.flux[idx[i]])})
            rows.append(row)
            for hour in [-3,-2,-1,1,2,3]:
                distance = abs(s.cad-(e.cadence+30*hour))
                j = np.argmin(np.where(use,distance,1e10))
                if not use[j] or distance[j]>2:
                    continue
                z = local_estimate(s,j,use,avg,R)
                if z is None:
                    continue
                shifts.append(dict(**event,hour=hour,control=s.cad[j],z=z[2]/noise,
                                   fraction=z[2]/amp,sign=decision(z[2],noise,amp)))
        cover.append(dict(**meta,status='ok',peaks=len(observed),kept=accepted,
                          gain=gain,pairs=use.sum(),sigma=noise))
    for k,obj in [('coverage',cover),('peaks',rows),('controls',shifts)]:
        pd.DataFrame(obj).to_csv(ROOT/f'{k}.csv',index=False,float_format='%.13g')
    for t in (rows,shifts):
        print(pd.crosstab(pd.DataFrame(t).stage,pd.DataFrame(t).sign))


if __name__=='__main__':
    run()
