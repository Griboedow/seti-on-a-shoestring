"""Post-analysis diagnostics conditional on clustering and the exact empirical transition graph."""
import csv
import json
import numpy as np
from arrivals import HERE, DT, counts, gain, phase, table

def trails(z,rng):
    # Randomized Hierholzer traversal preserves both endpoints and all directed edge counts.
    edges=[list(rng.permutation(z[1:][z[:-1]==v])) for v in range(3)]
    path=[z[0]]
    out=[]
    while path:
        e=edges[path[-1]]
        if e:
            path.append(e.pop())
        else:
            out.append(path.pop())
    return np.array(out[::-1])

def read_epochs():
    with (HERE/'epochs.csv').open() as f:
        rows=list(csv.DictReader(f))
    d=sum(r['set']=='D' for r in rows)
    t=[np.fromstring(r['arrival_ticks_from_start'],dtype='int64',sep=' ')*DT for r in rows]
    z=[np.array(list(map(int,r['rank_sequence']))) for r in rows]
    return d,t,z

def audit(d,t,z,f):
    rng=np.random.default_rng(20261216)
    labels=[np.cumsum(np.r_[0,np.diff(x)>=10]) for x in t[d:]]
    for _ in range(499):
        seqs=[trails(x,rng) for x in z]
        copies=[x+rng.uniform(-5,5,index[-1]+1)[index] for x,index in zip(t[d:],labels)]
        yield gain(counts(seqs[:d]),counts(seqs[d:])),phase(copies,f)[0]

if __name__=='__main__':
    d,t,z=read_epochs()
    f=json.loads((HERE/'frequency.json').read_text())['freq']
    control=np.array(list(audit(d,t,z,f)))
    table('diagnostics',['edge_preserving_gain','cluster_jitter_power'],control)
    actual=[gain(counts(z[:d]),counts(z[d:])),phase(t[d:],f)[0]]
    print((1+np.sum(control>=actual,axis=0))/500)
