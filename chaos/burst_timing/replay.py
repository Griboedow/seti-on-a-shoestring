"""Replay a hypothetical transmitter on observed activity stretches. No use of validation fits."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from catalogue import SETS,load_groups,table
from receiver import stretches,sample,train,metrics,nulls,tails,decision

CONDITIONS=('bounded','10ms','30ms','loss20','loss50','loss_runs','fine','off_grid','partial',
            'clock','lattice','ratio','one_slot','permuted','correlated')
REPS=40

def periods(d,arm,f,phase,rng):
    # The timestamp of release restarts the ready-time process.
    n=len(d)
    bits=rng.integers(0,2,n)
    applied=rng.uniform(size=n)
    if arm=='permuted':
        return rng.permutation(d),np.zeros(n)
    if arm=='correlated':
        x=np.log(d)
        mu=x.mean()
        sd=max(.2,x.std())
        z=rng.normal(size=n)
        for i in range(1,n):
            z[i]=.7*z[i-1]+np.sqrt(.51)*z[i]
        return np.exp(np.clip(mu+sd*z,np.log(.1),np.log(180))),np.zeros(n)
    if arm=='clock':
        ready=np.cumsum(d)
        shifted=ready+.04*((phase+bits/2-ready/.04)%1)
        return np.diff(np.r_[0,shifted]),shifted-ready
    k={'ratio':1,'lattice':0}.get(arm,2)
    if arm=='one_slot':
        bits[:]=0
    x=np.log(d)*f
    for i in range(1,n):
        if arm!='partial' or applied[i]<2/3:
            x[i]+=(k*x[i-1]+phase+.5*bits[i]-x[i])%1
    out=np.exp(x/f)
    return out,out-d

def keep_events(u,arm):
    if arm=='loss_runs':
        loss=np.empty(len(u),bool)
        loss[0]=u[0]<.2
        for i in range(1,len(u)):
            loss[i]=u[i]<(2/3 if loss[i-1] else 1/12)
        return ~loss
    return u>={'loss20':.2,'loss50':.5}.get(arm,0.)

def observed(groups,arm,f,phase,seed):
    rng=np.random.default_rng(seed)
    jitter={'10ms':.010,'30ms':.030}.get(arm,.002)
    out=[]
    delays=[]
    for tick,t in stretches(groups):
        ready=np.diff(t)
        err=rng.normal(size=len(t))
        miss=rng.random(len(t))
        d,delay=periods(ready,arm,f,phase,rng)
        released=np.r_[0,np.cumsum(d)]
        inside=released<=t[-1]-t[0]+1e-8
        seen=keep_events(miss,arm)&inside
        recorded=np.sort(np.rint((released[seen]+jitter*err[seen])/tick)*tick)
        if len(recorded):
            out.append((tick,recorded))
        if len(delay)>1:
            delays.extend((delay[1:]/ready[1:])[inside[2:]])
    return sample(out),delays

def trial(task):
    source,arm,i=task
    base=5680+100000*list(SETS).index(source)+i*100
    groups=load_groups()
    f={'fine':56.,'off_grid':24.+1/128}.get(arm,24.)
    phi=np.random.default_rng(base).uniform(0,.5)
    results=[observed(groups[key],arm,f,phi,base+j+1) for j,key in enumerate(SETS[source])]
    discovery,*validation=[s for s,_ in results]
    models=train(discovery)
    rows=[metrics(s,models) for s in validation]
    q=[]
    for j,(s,row) in enumerate(zip(validation,rows)):
        if not row['shape']:
            q.append(None)
            continue
        p=tails(row['score'],nulls(s,models[0],np.random.default_rng(base+10+j)))
        q.append(max(p))
    passes=all(p is not None and p<=.005 for p in q)
    selected=models[0]['f']
    delays=np.concatenate([np.array(d) for _,d in results])
    return dict(source=source,arm=arm,trial=i,frequency=f,selected=selected,
                scale_match=abs(selected-f)<=1/64,pairs_train=discovery.n,
                pairs_A=validation[0].n,pairs_B=validation[1].n,
                score_A=round(rows[0]['score'],7),score_B=round(rows[1]['score'],7),
                max_p_A=q[0],max_p_B=q[1],passes=passes,
                delay_fraction=round(float(np.median(delays)),8))

def summarize(rows):
    out=[]
    for source in SETS:
        for arm in CONDITIONS:
            sub=[r for r in rows if r['source']==source and r['arm']==arm]
            def median(key):
                return round(float(np.median([float(r[key]) for r in sub])),5)
            good=[r for r in sub if str(r['passes'])=='True']
            out.append(dict(source=source,arm=arm,trials=len(sub),passes=len(good),
                            recovered=sum(str(r['scale_match'])=='True' for r in good),
                            selected_true_scale=sum(str(r['scale_match'])=='True' for r in sub),
                            median_pairs_A=median('pairs_A'),median_pairs_B=median('pairs_B'),
                            median_score_A=median('score_A'),median_score_B=median('score_B'),
                            median_delay_fraction=median('delay_fraction')))
    return out

if __name__=='__main__':
    from study import locked
    locked()
    tasks=[(src,arm,i) for src in SETS for arm in CONDITIONS for i in range(REPS)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(trial,tasks,chunksize=8))
    table('trials.csv',rows)
    summary=summarize(rows)
    table('sensitivity.csv',summary)
    print([(r['source'],r['arm'],r['passes'],r['recovered']) for r in summary])
