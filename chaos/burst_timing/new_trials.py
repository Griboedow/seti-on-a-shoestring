"""Independent replay for the three-slot revision. Includes the original alias as a control."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from catalogue import SETS,load_groups,table
from receiver import sample,stretches
from replay import periods,keep_events
from revision import extra,checked,train_three,assess

SOURCES={**SETS,'20121102A':('L1','L2','L3')}
ARMS=('allowed','10ms','30ms','loss20','loss50','antipodal','one_slot','all_three',
       'clock','lattice','ratio','permuted','correlated')
REPS=20

def intervals(d,arm,f,p,rng):
    if arm not in ('allowed','10ms','30ms','loss20','loss50','all_three'):
        return periods(d,arm,f,p,rng)[0]
    bits=rng.integers(0,3 if arm=='all_three' else 2,len(d))
    x=f*np.log(d)
    for i in range(1,len(x)):
        x[i]+=(2*x[i-1]+p+bits[i]/3-x[i])%1
    return np.exp(x/f)

def simulate(groups,arm,phase,seed):
    rng=np.random.default_rng(seed)
    jitter={'10ms':.010,'30ms':.030}.get(arm,.002)
    out=[]
    for tick,t in stretches(groups):
        err=rng.normal(size=len(t))
        miss=rng.random(len(t))
        d=intervals(np.diff(t),arm,24.,phase,rng)
        released=np.r_[0,np.cumsum(d)]
        seen=keep_events(miss,arm)&(released<=t[-1]-t[0]+1e-8)
        x=np.sort(np.rint((released[seen]+jitter*err[seen])/tick)*tick)
        if len(x):
            out.append((tick,x))
    return sample(out)

def run(task):
    source,arm,i=task
    base=965842+list(SOURCES).index(source)*10000+20*i
    phase=np.random.default_rng(base).uniform()
    data=extra() if source=='20121102A' else load_groups()
    early,*hold=[simulate(data[k],arm,phase,base+j+1) for j,k in enumerate(SOURCES[source])]
    fits=train_three(early)
    a,b=[assess(s,fits,np.random.default_rng(base+j+10)) for j,s in enumerate(hold)]
    def fraction(r):
        return round(r['forbidden']/r['pairs'],5) if r['pairs'] else None
    return dict(source=source,arm=arm,trial=i,selected=fits[0]['f'],pairs_A=a['pairs'],pairs_B=b['pairs'],
                t_A=round(a['t'],6),t_B=round(b['t'],6),forbidden_A=fraction(a),forbidden_B=fraction(b),
                pass_A=a['passes'],pass_B=b['passes'],passes=a['passes'] and b['passes'])

def summarize(rows):
    out=[]
    for src in SOURCES:
        for arm in ARMS:
            sub=[r for r in rows if r['source']==src and r['arm']==arm]
            passed=[r for r in sub if str(r['passes'])=='True']
            out.append(dict(source=src,arm=arm,trials=len(sub),passes=len(passed),
                            recovered=sum(abs(float(r['selected'])-24)<=1/64 for r in passed),
                            median_t_A=round(float(np.median([float(r['t_A']) for r in sub])),5),
                            median_t_B=round(float(np.median([float(r['t_B']) for r in sub])),5)))
    return out

if __name__=='__main__':
    checked()
    tasks=[(src,arm,i) for src in SOURCES for arm in ARMS for i in range(REPS)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(run,tasks,chunksize=8))
    table('revision_trials.csv',rows)
    summary=summarize(rows)
    table('revision_sensitivity.csv',summary)
    print([(r['source'],r['arm'],r['passes'],r['recovered']) for r in summary])
