"""Refit failed interval solutions without using later photons."""
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

from clock_search import HERE,SCRATCH,choose,evaluate,DT,kernel
from correct import scheduled,midpoint

CASES = [('steady',0.,0.,0.),('small',.12,0.,0.),('moderate',.4,0.,0.),
         ('large',.75,0.,0.),('one_year',0.,365.25,499.),('two_years',0.,730.5,792.)]


def loose(early,base,strict,used):
    if used or not base['forecast']:
        return strict,False
    tau = early[:,0]-100
    period = base['period']
    offset = base['offset']
    for _ in range(3):
        cycles = np.rint((tau-offset)/period)
        distance = abs((tau-offset)-cycles*period)
        order = np.argsort(distance,kind='stable')
        keep = order[distance[order]<=2*DT+1.e-10]
        _,i = np.unique(cycles[keep],return_index=True)
        keep = keep[i]
        if len(keep)<6 or len(np.unique(early[keep,2]))<2:
            return strict,False
        n,t = cycles[keep],tau[keep]
        center = n.mean()
        period = ((n-center)@(t-t.mean()))/np.sum((n-center)**2)
        if not .75<=period<=12.:
            return strict,False
        offset = (t.mean()-period*center)%period
    return dict(base,period=period,offset=offset),True


def compute(k,b,nstars,seed,p,offset,pred,late):
    outcome = evaluate(late,pred,nstars,np.random.default_rng([k,seed,71]))
    inferred = pred.get('period',np.nan)
    drift = 800*(inferred/p-1)/DT
    mid = np.mean(b[[0,-1],0])
    t = offset+p*np.rint((mid-100-offset)/p)
    delta = t-pred.get('offset',np.nan)
    error = abs(delta-inferred*np.rint(delta/inferred))/DT
    return dict(inferred=inferred,drift=drift,later_offset=error,
                recovered=int(outcome['passed'] and abs(drift)<=1 and error<=1),**outcome)


def per_star(args):
    k,nstars = args
    file = SCRATCH/f'{k}_soft.csv'
    if file.exists():
        return pd.read_csv(file)
    a,b = [np.load(SCRATCH/f'{k}_{stage}.npy') for stage in ['early','late']]
    rows = []
    for seed in range(2000,2064):
        rng = np.random.default_rng([260926,k,seed])
        p = np.exp(rng.uniform(np.log(.75),np.log(12.)))
        offset,phase = rng.uniform(0.,p),rng.uniform(0,2*np.pi)
        for tag,jitter,orbit,seconds in CASES:
            wave = (orbit,seconds,phase) if orbit else None
            e,ne,ae,he = scheduled(a,p,offset,.3,jitter,[83,k,seed,0],wave)
            l,nl,al,hl = scheduled(b,p,offset,.3,jitter,[83,k,seed,1],wave)
            base = choose(e)
            fixed,used = midpoint(e,base)
            revised,changed = loose(e,base,fixed,used)
            m = compute(k,b,nstars,seed,p,offset,fixed,l)
            r = compute(k,b,nstars,seed,p,offset,revised,l) if changed else m
            row = dict(kepid=k,seed=seed,case=tag,period=p,offset=offset,phase=phase,emitted=ne+nl,
                       covered=ae+al,added=he+hl,forecast=int(base['forecast']),
                       feasible=int(used),refit=int(changed))
            for method,data in [('mid',m),('soft',r)]:
                row.update({method+'_'+key:value for key,value in data.items()})
            rows.append(row)
    pd.DataFrame(rows).to_csv(file,index=False,float_format='%.13g')
    return pd.read_csv(file)


def stats(table):
    rows = []
    for tag,a in table.groupby('case'):
        delta = a.soft_recovered-a.mid_recovered
        bystar = delta.groupby(a.kepid).mean().to_numpy()
        rng = np.random.default_rng(24921)
        trial = rng.choice(bystar,size=(20000,len(bystar))).mean(axis=1)
        lo,hi = np.quantile(trial,[.025,.975])
        rows.append(dict(case=tag,trials=len(a),forecast=a.forecast.sum(),feasible=a.feasible.sum(),
                         refit=a.refit.sum(),earlier=a.mid_recovered.sum(),new=a.soft_recovered.sum(),
                         gains=(delta==1).sum(),losses=(delta==-1).sum(),change=delta.mean(),
                         lower=lo,upper=hi))
    return pd.DataFrame(rows)


def main():
    kernel()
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
    with ProcessPoolExecutor(2) as pool:
        for i,df in enumerate(pool.map(per_star,[(k,nstars) for k in stars])):
            runs.append(df)
            print(i+1,len(stars),stars[i],time.strftime('%T'),round(time.monotonic()-start,1),'s',flush=True)
    table = pd.concat(runs,ignore_index=True)
    table.to_csv(HERE/'soft_trials.csv.gz',index=False,float_format='%.13g',
                 compression={'method':'gzip','mtime':0})
    totals = stats(table)
    totals.to_csv(HERE/'soft.csv',index=False,float_format='%.10g')
    print(totals.to_string(index=False))


if __name__=='__main__':
    main()
