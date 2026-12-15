"""Post-fit accounting with known simulation labels. This module never reads sky bits."""
from copy import deepcopy
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from catalogue import load_groups,read,table
from receiver import stretches
from replay import keep_events
from new_trials import SOURCES,simulate,intervals
from revision import extra,train_three,checked

def account(groups,arm,phase,seed,model):
    rng=np.random.default_rng(seed)
    jitter=.010 if arm=='10ms' else .002
    # Across all emitted data positions, count only consecutive, non-erased, correct triples as aligned.
    sent=received=erased=unaligned=correct=wrong=0
    for tick,t in stretches(groups):
        err=rng.normal(size=len(t))
        miss=rng.random(len(t))
        bits=deepcopy(rng).integers(0,2,len(t)-1)
        d=intervals(np.diff(t),arm,24.,phase,rng)
        released=np.r_[0,np.cumsum(d)]
        inside=released<=t[-1]-t[0]+1e-8
        sent+=int(inside[2:].sum())
        seen=np.flatnonzero(keep_events(miss,arm)&inside)
        if len(seen)<3:
            continue
        observed=np.rint((released[seen]+jitter*err[seen])/tick)*tick
        order=np.argsort(observed,kind='stable')
        use=order[np.r_[True,np.diff(observed[order])>=.1]]
        origin=seen[use]
        g=np.diff(observed[use])
        good=(g>=1)&(g<=180)
        i=np.flatnonzero(good[:-1]&good[1:])
        received+=len(i)
        z=model['f']*(np.log(g[i+1])-2*np.log(g[i]))-model['phase']
        slot=np.floor(3*z+.5).astype(int)%3
        contiguous=(origin[i]+1==origin[i+1])&(origin[i+1]+1==origin[i+2])
        erased+=int((slot==2).sum())
        unaligned+=int(((slot!=2)&~contiguous).sum())
        clean=(slot!=2)&contiguous
        matches=slot[clean]==bits[origin[i[clean]+2]-1]
        correct+=int(matches.sum())
        wrong+=int((~matches).sum())
    assert correct+wrong+erased+unaligned==received
    return np.array([sent,received,erased,unaligned,correct,wrong])

def audit(row):
    source=row['source']
    arm=row['arm']
    seed=965842+list(SOURCES).index(source)*10000+20*int(row['trial'])
    phase=np.random.default_rng(seed).uniform()
    data=extra() if source=='20121102A' else load_groups()
    first,*hold=SOURCES[source]
    fitted=train_three(simulate(data[first],arm,phase,seed+1))[0]
    assert fitted['f']==float(row['selected'])
    z=[account(data[k],arm,phase,seed+j+2,fitted) for j,k in enumerate(hold)]
    assert [r[1] for r in z]==[int(row['pairs_A']),int(row['pairs_B'])]
    return np.sum(z,axis=0)

def aggregate(rows,results):
    out=[]
    for src in SOURCES:
        for arm in ('allowed','10ms','loss20','loss50'):
            subset=[a for r,a in zip(rows,results) if r['source']==src and r['arm']==arm]
            sent,received,erased,unaligned,correct,wrong=np.sum(subset,axis=0)
            out.append(dict(source=src,arm=arm,trials=len(subset),sent=sent,eligible=received,
                            erased=erased,unaligned_outputs=unaligned,correct=correct,wrong=wrong,
                            aligned_fraction_sent=round(correct/sent,5),
                            aligned_fraction_output=round(correct/(received-erased),5)))
    return out

if __name__=='__main__':
    checked()
    rows=[r for r in read('revision_trials.csv') if r['arm'] in ('allowed','10ms','loss20','loss50')]
    with ProcessPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(audit,rows,chunksize=8))
    table('symbols.csv',aggregate(rows,results))
