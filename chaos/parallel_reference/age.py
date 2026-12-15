"""Descriptive age of an already scored forecast. No new sky decision."""
import numpy as np
from compare import groupings, paired, phase
from read import HERE, records, table
from reduction import DATES


def summarize(events,x):
    times = records('times.csv')
    day = np.array([int(r['mjd']) for r in events])
    group = np.array([int(r['group']) for r in events])
    age = np.array([float(r['age_s']) for r in events])
    elapsed = np.zeros(len(day))
    layout = []
    for d in DATES:
        for g in range(4):
            q = (day==d)&(group==g)
            train,test = [np.array([float(r['utc_s']) for r in times if int(r['mjd'])==d and
                                    int(r['group'])==g and r['role']==role]) for role in ('train','test')]
            elapsed[q] = test-train[-1]
            np.testing.assert_allclose(age[q],test-train.mean(),atol=1e-8)
            layout.append(dict(mjd=d,group=g,train_pulses=len(train),span_s=np.ptp(train),
                               first_from_last_s=elapsed[q].min(),last_from_last_s=elapsed[q].max(),
                               first_from_mean_s=age[q].min(),last_from_mean_s=age[q].max()))
    pairs,_,_ = groupings(events)
    assert np.all(elapsed>0)
    a,b = x[:,0],x[:,2]
    assigned = paired(a,b,pairs)
    rows = []
    for origin,values in [('last',elapsed),('mean',age)]:
        for d in (0,*DATES):
            keep = (day==d) | (d==0)
            for edge in [-1,*np.arange(0,np.max(values),5)]:
                q = keep if edge<0 else keep&(values>=edge)&(values<edge+5)
                if not q.any():
                    continue
                # A pair is counted once, at the age of its later member.
                include = q[pairs[1]]
                stats = phase(a[q],b[q])
                rows.append(dict(origin=origin,mjd=d,start_s=int(edge),
                                 groups=len(set(zip(day[q],group[q]))),
                                 first_s=float(values[q].min()),median_s=float(np.median(values[q])),
                                 last_s=float(values[q].max()),**stats,
                                 pairs=int(include.sum()),correct=int(assigned[include].sum())))
    return layout,rows


if __name__ == '__main__':
    with np.load(HERE/'observed.npz',allow_pickle=False) as m:
        layout,rows = summarize(records('events.csv'),m['field'])
    table('layout.csv',layout)
    table('age.csv',rows)
