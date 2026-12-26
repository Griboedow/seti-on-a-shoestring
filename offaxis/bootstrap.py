"""Refit synthetic flashes on four real Kepler images at a time."""
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

from joint import ROOT, MODELS, centers, fit, footprint, recorded, stack, targets
from camera import Fits


def save(table,name):
    pd.DataFrame(table).to_csv(ROOT/f'{name}.csv',index=False,float_format='%.10g')


def after_fit(t,frames,n=2048):
    data = recorded(t,frames)
    eligible = [np.flatnonzero(p['usable'] & (abs(p['cadence']-p['cadence'][i])>12))
                for p,i,_ in data]
    forecast = np.array([t.east,t.north])
    for m,model in enumerate(MODELS):
        begin = time.monotonic()
        rng = np.random.default_rng([260917, t.kepid, m, n])
        ref,_ = fit(data,forecast,model)
        source = np.array([ref['east'],ref['north']])
        for i in range(n):
            new = []
            for j,(p,_,_) in enumerate(data):
                idx = rng.choice(eligible[j])
                xy = centers(p,idx,source[None])
                signal = footprint(p['xy_all'],xy,model[1],model[2])[0]
                new.append((p,idx,p['data'][idx]+ref[f'flux{j}']*signal))
            r,_ = fit(new,forecast,model)
            if r is not None:
                yield dict(kepid=t.kepid,trial=i,**r)
            if (i+1)%256==0 or i+1==n:
                print(t.kepid,model[0],i+1,round(time.monotonic()-begin,1),'s',flush=True)


def summarize(table,actual):
    rows = []
    for (k,model),g in table.groupby(['kepid','model']):
        r = actual[(actual.kepid==k)&(actual.model==model)].iloc[0]
        row = dict(kepid=k,model=model,valid=len(g),edges=g.edge.sum())
        for field in ['loss','worst','discrepancy']:
            x = abs(g[field])
            row[field+'_median'] = x.median()
            row[field+'_p95'] = x.quantile(.95)
            row[field+'_larger'] = (x>=abs(r[field])).sum()
        rows.append(row)
    return rows


def run(n=2048):
    results = []
    actual = pd.read_csv(ROOT/'joint.csv')
    for t in targets().itertuples():
        frames = stack(t)
        results.extend(after_fit(t,frames,n))
        if n==2048:
            pd.DataFrame(results).to_csv(ROOT/'scratch'/f'{t.kepid}_bootstrap.csv.gz',index=False)
    checks = summarize(pd.DataFrame(results),actual)
    print(pd.DataFrame(checks).round(2).to_string(index=False))
    if n==2048:
        save(checks,'goodness')


if __name__ == '__main__':
    (ROOT/'scratch').mkdir(exist_ok=True)
    run(16 if '--quick' in sys.argv else 2048)
