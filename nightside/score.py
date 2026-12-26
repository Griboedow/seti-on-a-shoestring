"""Cross-quarter predictions and paired sensitivity. Fluxes are in ppm."""
import sys
import numpy as np
import pandas as pd
from physics import ROOT
from extract import MODELS

LEVELS = [0,100,500,2000,10000]


def score(quarters,day,night,error,bound):
    amp = night.mean(axis=0)
    d = day.mean(axis=0)
    scale = np.maximum(error,night.std(axis=0,ddof=1)/np.sqrt(len(quarters)))
    z = (amp-bound)/scale
    pos = (z>=3)&(night.min(axis=0)>bound)&(d>0)
    return pd.DataFrame(dict(day=d,night=amp,error=scale,z=z,low=night.min(axis=0),passed=pos))


def evaluate(k,group,bound,simulation,settings=None):
    scenarios = [('exact',0)] if not simulation else [(m,v) for m in MODELS for v in LEVELS]
    if settings is not None:
        scenarios = settings
    quarters,day,night,boots = [],[],[],[]
    df = []
    for q,g in group.groupby('quarter'):
        if len(g)<4:
            continue
        rng = np.random.default_rng([k,q,551])
        n = len(g)
        d = np.column_stack([g.day+level*g['d_'+m] for m,level in scenarios])
        x = np.column_stack([g.night+level*g['n_'+m] for m,level in scenarios])
        quarters.append(q)
        day.append(np.median(d,axis=0))
        night.append(np.median(x,axis=0))
        df.append(dict(kepid=k,quarter=q,channel=g.channel.iloc[0],n=n,day=day[-1][0],night=night[-1][0]))
        ix = (rng.integers(n,size=(4096,(n+2)//3,1))+np.arange(3))%n
        ix = ix.reshape(4096,-1)[:,:n]
        # Exact and day-only additions are constant to numerical precision.
        draws = np.median(x[ix,0],axis=1)
        cols = []
        for j in range(len(scenarios)):
            shift = x[:,j]-x[:,0]
            if np.ptp(shift)<1e-6:
                cols.append(draws+shift[0])
            else:
                cols.append(np.median(x[ix,j],axis=1))
        boots.append(np.column_stack(cols))
    if len(quarters)<3 or len(set(r['channel'] for r in df))<2:
        return None,df
    error = np.mean(boots,axis=0).std(axis=0,ddof=1)
    result = score(quarters,np.array(day),np.array(night),error,bound)
    result['kepid'] = k
    result['quarters'] = len(quarters)
    result['orbits'] = sum(r['n'] for r in df)
    result['model'] = [k[0] for k in scenarios]
    result['level'] = [k[1] for k in scenarios]
    return result,df


def run(later,simulation=False):
    stage = 'late' if later else 'early'
    catalog = pd.read_csv(ROOT/'catalog.csv')
    orbits = pd.read_csv(ROOT/f'{stage}_orbits.csv.gz')
    rows,summary = [],[]
    for k,g in orbits.groupby('kepid'):
        data,q = evaluate(k,g,catalog[catalog.kepid==k].bound.iloc[0],simulation)
        summary.extend(q)
        if data is not None:
            rows.append(data)
    scores = pd.concat(rows,ignore_index=True)
    scores = scores.merge(catalog[['kepid','kepler_name','bound','stress']]).sort_values(
        ['z','kepid'],ascending=[False,True]).reset_index(drop=True)
    if not simulation:
        scores.to_csv(ROOT/f'{stage}_results.csv',index=False,float_format='%.12g')
        pd.DataFrame(summary).to_csv(ROOT/f'{stage}_quarters.csv',index=False,float_format='%.12g')
        print(stage,len(scores),scores.orbits.sum(),scores.passed.sum())
        print(scores.head(5).round(2).to_string(index=False))
    return scores


def select(early):
    chosen = early[early.passed].copy()
    if not len(chosen):
        chosen = early.iloc[:1].copy()
    chosen['diagnostic'] = ~chosen.passed
    return chosen.to_csv(index=False,float_format='%.12g')


def compare(a,b):
    joint = a.merge(b,on=['kepid','level','model','bound','stress','kepler_name'],suffixes=('_early','_late'))
    joint['consistent'] = abs(joint.night_early-joint.night_late)<=3*np.hypot(joint.error_early,joint.error_late)
    joint['both'] = joint.passed_early&joint.passed_late&joint.consistent
    joint['stress_both'] = (joint.both&(joint.night_early-joint.stress>=3*joint.error_early)&
                            (joint.night_late-joint.stress>=3*joint.error_late)&
                            (joint.low_early>joint.stress)&(joint.low_late>joint.stress))
    return joint


def main(later,simulate):
    e = run(False)
    file = ROOT/'forecast.csv'
    if not later:
        file.write_text(select(e))
        return
    assert file.read_text()==select(e)
    l = run(True)
    pairs = compare(e,l)
    pairs.to_csv(ROOT/'pairs.csv',index=False,float_format='%.12g')
    print('paired',len(pairs),pairs.both.sum(),pairs.stress_both.sum())
    if simulate:
        joint = compare(run(False,True),run(True,True))
        joint.to_csv(ROOT/'trials.csv.gz',index=False,float_format='%.12g',
                     compression=dict(method='gzip',mtime=0))
        out = joint.groupby(['model','level']).agg(hosts=('kepid','size'),early=('passed_early','sum'),
                  later=('passed_late','sum'),both=('both','sum'),stress=('stress_both','sum'))
        print(out)
        out.to_csv(ROOT/'recovery.csv')


if __name__=='__main__':
    main('--late' in sys.argv,'--simulate' in sys.argv)
