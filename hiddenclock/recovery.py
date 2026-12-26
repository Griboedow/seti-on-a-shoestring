"""Refit the unknown clock in every real light curve after synthetic insertion."""
import sys
import time
import numpy as np
import pandas as pd

from clock_search import HERE, SCRATCH, DT, choose, evaluate
from extract import flags

N = 16
COLS = ['kepid','seed','level','rate','left','period','planned','added','n_early',
        'n_late','forecast','inferred','gain','votes','devices','rank','passed',
        'right_period','right_phase','recovered']


def prepare(data,period,offset,rng):
    # The model sweeps whether or not a cadence was available.
    first,last = data[0,0],data[-1,0]
    ref = 100+offset
    times = ref+period*np.arange(np.floor((first-ref)/period),np.ceil((last-ref)/period)+1)
    strength = rng.random(len(times))
    j = np.searchsorted(data[:,0],times)
    r = np.clip(j,0,len(data)-1)
    l = np.clip(j-1,0,len(data)-1)
    idx = np.where(abs(data[l,0]-times)<=abs(data[r,0]-times),l,r)
    active = abs(data[idx,0]-times)<=.5*DT
    return idx[active],strength[active]


def insert(data,planned,level,left):
    hits = data[:,-1].astype(bool)
    sub = data[planned]
    power = level*sub[:,6]
    found = flags(sub[:,3]+left*power,sub[:,4]+power,sub[:,5],power*(1-left))
    hits[planned] = found
    return data[hits,:3],int(found.sum())


def scramble(data,rng):
    chosen = []
    for q in np.unique(data[:,1]):
        group = data[data[:,1]==q]
        chosen.append(group[rng.choice(len(group),size=int(group[:,-1].sum()),replace=False),:3])
    return np.vstack(chosen)


def trial(k,seed,arr,nstars):
    rng = np.random.default_rng([k,seed,6578])
    a,b = arr
    assert a[-1,0]<b[0,0]
    period = np.exp(rng.uniform(np.log(.75),np.log(12.)))
    offset = rng.uniform(0.,period)
    visits = [prepare(x,period,offset,rng) for x in arr]
    rows = []
    cache = {}
    conditions = [(f,r,0.) for r in (.10,.30) for f in (.005,.02)]
    for j,(level,rate,left) in enumerate(conditions+[(.02,.30,.25),(0.,0.,0.)]):
        if not level:
            e,l = [scramble(x,rng) for x in arr]
            planned,added = 0,0
        else:
            ids = [idx[u<rate] for idx,u in visits]
            (e,ne),(l,nl) = [insert(x,ii,level,left) for x,ii in zip(arr,ids)]
            planned,added = sum(map(len,ids)),ne+nl
        key = e[:,0].tobytes()
        if key not in cache:
            cache[key] = choose(e)
        pred = cache[key]
        result = evaluate(l,pred,nstars,np.random.default_rng([k,seed,51]))
        inferred = pred.get('period',np.nan)
        ok = level>0 and abs(inferred/period-1)*800<=DT
        phase = False
        if ok:
            # Compare the true and fitted train at the midpoint of the later baseline.
            center = np.mean(b[[0,-1],0])
            actual = 100+offset+period*np.rint((center-100-offset)/period)
            age = actual-100-pred['offset']
            phase = bool(abs(age-inferred*np.rint(age/inferred))<=DT)
        rows.append(dict(kepid=k,seed=seed,level=level,rate=rate,left=left,
                        period=period if level else np.nan,planned=planned,added=added,
                        n_early=len(e),n_late=len(l),forecast=pred['forecast'],inferred=inferred,
                        gain=pred.get('gain',np.nan),right_period=int(ok),right_phase=int(phase),
                        recovered=int(result['passed'] and ok and phase),**result))
    return rows


def summary(table):
    stats = table.groupby(['level','rate','left']).agg(
        trials=('seed','size'),planned=('planned','sum'),added=('added','sum'),
        forecasts=('forecast','sum'),right_period=('right_period','sum'),
        right_phase=('right_phase','sum'),passes=('passed','sum'),recovered=('recovered','sum'))
    print(stats.to_string())
    return stats


def main():
    start = time.monotonic()
    keys = []
    for stage in ['early','late']:
        df = pd.read_csv(HERE/f'{stage}_coverage.csv')
        g = df[df.status=='ok'].groupby('kepid').channel.nunique()
        if stage=='early':
            nstars = len(g)
        keys.append(set(g[g>=2].index))
    stars = sorted(keys[0]&keys[1])
    runs = []
    print(len(stars),'stars with two channels per half',flush=True)
    for i,k in enumerate(stars):
        dest = SCRATCH/f'{k}_recover.csv'
        if not dest.exists():
            arr = [np.load(SCRATCH/f'{k}_{stage}.npy') for stage in ['early','late']]
            rows = []
            for seed in range(N):
                rows.extend(trial(k,seed,arr,nstars))
            pd.DataFrame(rows,columns=COLS).to_csv(dest,index=False,float_format='%.12g')
        runs.append(pd.read_csv(dest))
        print(i+1,k,runs[-1].recovered.sum(),'recoveries, elapsed',
              round(time.monotonic()-start,1),'s',flush=True)
    all_rows = pd.concat(runs)
    all_rows.to_csv(HERE/'trials.csv.gz',index=False,float_format='%.12g',
                    compression=dict(method='gzip',mtime=0))
    summary(all_rows).to_csv(HERE/'recovery.csv')


if __name__ == '__main__':
    main()
