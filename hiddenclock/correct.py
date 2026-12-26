"""Refine a clock's timing by intersecting the intervals implied by the same pulses."""
import time
import numpy as np
import pandas as pd
from clock_search import HERE,SCRATCH,DT,choose,evaluate
from recovery import insert


def midpoint(early,pred):
    if not pred['forecast']:
        return pred,False
    tau = early[:,0]-100
    cycle = np.rint((tau-pred['offset'])/pred['period'])
    keep = abs(tau-pred['offset']-cycle*pred['period'])<=.75*DT+1e-10
    k,t = cycle[keep],tau[keep]
    if len(np.unique(k))!=len(k):
        return pred,False
    order = np.argsort(k)
    j,i = np.tril_indices(len(k),-1)
    delta = t[order[j]]-t[order[i]]
    cycles = k[order[j]]-k[order[i]]
    lo = max(.75,np.max((delta-DT)/cycles))
    hi = min(12.,np.min((delta+DT)/cycles))
    if lo>hi:
        return pred,False
    period = (lo+hi)/2
    shifts = t-k*period
    assert np.ptp(shifts)<=DT+1e-10
    offset = ((shifts.max()+shifts.min())/2)%period
    return dict(pred,period=period,offset=offset),True


def scheduled(data,period,offset,rate,jitter,seed,wave=None):
    t = data[:,0]
    start = 100+offset
    epoch = np.arange(np.floor((t[0]-start)/period)-1,np.ceil((t[-1]-start)/period)+2)
    truth = start+epoch*period
    rng = np.random.default_rng(seed)
    used = rng.random(len(epoch))<rate
    arrival = truth+rng.normal(0,jitter*DT,len(epoch))
    if wave is not None:
        orbit,seconds,phase = wave
        arrival += (seconds/86400)*np.sin((truth-100)*2*np.pi/orbit+phase)
    selected = used & (arrival>=t[0]-DT/2)&(arrival<=t[-1]+DT/2)
    pulses = arrival[selected]
    right = np.searchsorted(t,pulses).clip(max=len(t)-1)
    left = np.maximum(0,right-1)
    idx = np.where(abs(t[right]-pulses)<abs(t[left]-pulses),right,left)
    idx = idx[abs(t[idx]-pulses)<=.5*DT]
    events,n = insert(data,idx,.02,0.)
    return events,len(pulses),len(idx),n


def trials(k,a,b,nstars):
    records = []
    for seed in range(1000,1032):
        rng = np.random.default_rng([260926,k,seed])
        period = np.exp(rng.uniform(np.log(.75),np.log(12.)))
        offset = rng.uniform(0.,period)
        for rate,jitter in [(.30,0.),(.10,0.),(.30,.12),(.30,.40)]:
            e,ne,ae,he = scheduled(a,period,offset,rate,jitter,[83,k,seed,0])
            l,nl,al,hl = scheduled(b,period,offset,rate,jitter,[83,k,seed,1])
            base = choose(e)
            fixed,used = midpoint(e,base)
            for estimator,pred in [('old',base),('mid',fixed)]:
                outcome = evaluate(l,pred,nstars,np.random.default_rng([k,seed,71]))
                inferred = pred.get('period',np.nan)
                drift = 800*(inferred/period-1)/DT
                center = np.mean(b[[0,-1],0])
                t = 100+offset+period*np.rint((center-100-offset)/period)
                gap = t-100-pred.get('offset',np.nan)
                distance = abs(gap-inferred*np.rint(gap/inferred))/DT
                records.append(dict(kepid=k,seed=seed,occupancy=rate,jitter=jitter,estimator=estimator,
                        period=period,offset=offset,emitted=ne+nl,covered=ae+al,added=he+hl,
                        forecast=int(pred['forecast']),feasible=int(used),
                        inferred=inferred,drift=drift,later_offset=distance,
                        recovered=int(outcome['passed'] and abs(drift)<=1 and distance<=1),**outcome))
    return pd.DataFrame(records)


def main():
    keys = []
    for stage in ['early','late']:
        df = pd.read_csv(HERE/f'{stage}_coverage.csv')
        g = df[df.status=='ok'].groupby('kepid').channel.nunique()
        if stage=='early':
            nstars = len(g)
        keys.append(set(g[g>=2].index))
    stars = sorted(keys[0]&keys[1])
    start = time.monotonic()
    runs = []
    for i,k in enumerate(stars):
        dest = SCRATCH/f'{k}_mid.csv'
        if not dest.exists():
            a,b = [np.load(SCRATCH/f'{k}_{stage}.npy') for stage in ['early','late']]
            trials(k,a,b,nstars).to_csv(dest,index=False,float_format='%.13g')
        runs.append(pd.read_csv(dest))
        print(i+1,len(stars),k,round(time.monotonic()-start,1),'s',flush=True)
    table = pd.concat(runs)
    table.to_csv(HERE/'interval_trials.csv.gz',index=False,float_format='%.13g',
                 compression=dict(method='gzip',mtime=0))
    table['used_drift'] = table.drift.where(table.feasible==1)
    table['absolute'] = abs(table.used_drift)
    s = table.groupby(['occupancy','jitter','estimator']).agg(
        trials=('seed','size'),emitted=('emitted','sum'),covered=('covered','sum'),
        added=('added','sum'),forecasts=('forecast','sum'),feasible=('feasible','sum'),
        drift=('used_drift','median'),absolute=('absolute','median'),
        passes=('passed','sum'),correct=('recovered','sum'))
    s.to_csv(HERE/'intervals.csv',float_format='%.10g')
    print(s.to_string())


if __name__ == '__main__':
    main()
