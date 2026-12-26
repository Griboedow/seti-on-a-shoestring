"""Re-run sky forecasting, ranking and joint imaging for synthetic repeaters."""
import sys
import time
from types import SimpleNamespace
import numpy as np
import pandas as pd

from joint import ROOT, MODELS, footprint, centers, targets, stack, fit
from repeat import select, matches
from camera import Fits
from bootstrap import save, summarize

SHAPES = {'round':(.50,.50),'narrow':(.40,.40),'elongated':(.44,.65),'variable':None}


def additions(rng, shape, t, p, idx):
    xy = centers(p,idx,np.array([[t.east,t.north]]))
    if shape == 'variable':
        sx,sy = rng.uniform(.40,.65,(2,len(idx),1))
        wing = rng.uniform(.06,.18,(len(idx),1))
        xy += rng.normal(0,.08,size=xy.shape)
    else:
        sx,sy = SHAPES[shape]
        wing = .12
    return t.amplitude*footprint(p['xy_all'],xy,sx,sy,wing)


def detections(t,frames,shape,n):
    rng = np.random.default_rng([260917,t.kepid,n,list(SHAPES).index(shape),1])
    hits = [[] for _ in range(n)]
    for roll in range(4):
        options = [q for q,p in frames.items() if p['row']['roll']==roll]
        choices = rng.choice(options,n)
        for q in options:
            p = frames[q]
            trials = np.flatnonzero(choices==q)
            valid = p['usable'].copy()
            for j in range(4):
                valid &= abs(p['cadence']-int(getattr(t,f'cad{j}')))>12
            idx = rng.choice(np.flatnonzero(valid),len(trials))
            added = additions(rng,shape,t,p,idx)
            catalog,_ = Fits(p).search(p['row'],idx=idx,added=added[:,:p['optimal_offset']])
            for i,e in catalog.items():
                if np.hypot(e['east']-t.east,e['north']-t.north)<=1.6:
                    hits[trials[i]].append((e,(p,idx[i],p['data'][idx[i]]+added[i])))
    return hits


def compete(hits,early,late):
    records,images = zip(*hits)
    a,b,c,d = records
    if np.hypot(a['east']-b['east'],a['north']-b['north'])>1.6:
        return None
    if not 1/1.4<=a['amplitude']/b['amplitude']<=1.4:
        return None
    old = early[~early.cadence.isin([a['cadence'],b['cadence']])]
    pred = select(pd.concat([old,pd.DataFrame([a,b])],ignore_index=True))
    if not pred or pred['cad0']!=a['cadence'] or pred['cad1']!=b['cadence']:
        return None
    old = late[~late.cadence.isin([c['cadence'],d['cadence']])]
    validated = matches(SimpleNamespace(**pred),pd.concat([old,pd.DataFrame([c,d])],ignore_index=True))
    if not validated['repeated'] or validated['cad2']!=c['cadence'] or validated['cad3']!=d['cadence']:
        return None
    return images,np.array([pred['east'],pred['north']])


def run(n=8192):
    rows = []
    actual = pd.read_csv(ROOT/'joint.csv')
    early,late = [pd.read_csv(ROOT/f'{stage}_images.csv.gz') for stage in ('early','late')]
    for t in targets().itertuples():
        frames = stack(t)
        discovery = early[(early.kepid==t.kepid)&(early.sign==1)]
        withheld = late[(late.kepid==t.kepid)&(late.sign==1)]
        for shape in SHAPES:
            start = time.monotonic()
            hits = detections(t,frames,shape,n)
            samples = []
            nfour = sum(len(h)==4 for h in hits)
            selected = 0
            for i,events in enumerate(hits):
                if len(events)==4:
                    win = compete(events,discovery,withheld)
                    if win is not None:
                        selected += 1
                        result,_ = fit(*win,MODELS[0])
                        if result is not None:
                            samples.append(dict(kepid=t.kepid,trial=i,**result))
                if (i+1)%1024==0:
                    print(t.kepid,shape,i+1,nfour,selected,len(samples),
                          round(time.monotonic()-start,1),'s',flush=True)
            row = dict(kepid=t.kepid,shape=shape,trials=n,localized=nfour,selected=selected,valid=len(samples))
            if samples:
                row.update(summarize(pd.DataFrame(samples),actual)[0])
            rows.append(row)
            if n==8192:
                pd.DataFrame(rows).to_csv(ROOT/'scratch'/'partial.csv',index=False)
    print(pd.DataFrame(rows).round(2).to_string(index=False))
    if n==8192:
        save(rows,'conditional')


if __name__ == '__main__':
    (ROOT/'scratch').mkdir(exist_ok=True)
    run(64 if '--quick' in sys.argv else 8192)
