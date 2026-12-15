"""Consistency of measured error flags and phase sectors, with a calibration-only fit."""
import itertools
import json
import sys
import numpy as np
from source import HERE, SAMPLE, MODES, STATIONS, pin
from measure import unit, save
from reference import grid, HALF, outside, design, results

WEIGHTS = np.array([4,2,1])
DIFF = np.array([i.bit_count() for i in range(8)])
ALL = np.array([(0,*p) for p in itertools.permutations(range(1,8))],np.uint8)


def plan(create=False):
    design()
    results()
    pin("label_plan",["pair_lock.json","labels.md","labels.py"],create)


def lock(create=False):
    pin("label_lock",["label_plan.json","consistency.csv","assignment.json"],create)


def allowed(v,flags):
    # For a feasible open arc every phase crossing changes at least one decision.
    end = np.unique((np.angle(v)[:,None]+np.array([-HALF,HALF]))%(2*np.pi))
    width = np.diff(np.r_[end,end[0]+2*np.pi])
    assert np.min(width)>1.e-11
    mid = (end+width/2)%(2*np.pi)
    errors = outside(np.angle(v*np.exp(-1j*mid[:,None])))
    ok = np.flatnonzero((errors==(flags!=0)).all(axis=1))
    if not len(ok):
        return np.nan,0,0.
    k = min(ok,key=lambda j:(-width[j],mid[j]))
    return mid[k],len(ok),width[k]


def classes(u,axis):
    x = np.angle(u*np.exp(-1j*axis))/(2*HALF)
    assert np.min(abs(x-np.floor(x)-.5))>1.e-12
    return np.floor(x+.5).astype(int)%8


def fit(tensors):
    # Count (nominal sector, received sector, measured error mask) on training rows.
    n = np.zeros((8,8,8),int)
    for a,b,y in tensors:
        np.add.at(n,(a,b,y),1)
    cost = np.zeros(len(ALL),int)
    for i,j,k in np.argwhere(n):
        cost += n[i,j,k]*DIFF[ALL[:,i]^ALL[:,j]^k]
    best = ALL[np.argmin(cost)].astype(int)
    return best,dict(minimum=int(cost.min()),ties=int((cost==cost.min()).sum()),
                     neighbors=int((DIFF[best^np.roll(best,1)]==1).sum()))


def test(labels,x,y,flags):
    pred = labels[x]^labels[y]
    idx = np.arange(len(pred))
    loss = DIFF[pred^flags[(idx[None,:]-idx[:,None])%len(pred)]].sum(axis=1)
    return int(loss[0]),np.mean(loss<=loss[0])


def study(symbols,flags):
    p = grid(symbols[0,0,0])
    x = classes(p,np.angle(p[0]**8)/8)
    records,train = [],[]
    for g,m,a in np.ndindex(2,2,3):
        if (g,m,a)==(0,0,0):
            continue
        v = unit(symbols[g,m,a])*p.conj()
        f = flags[g,m,a+2].reshape(1000,3)@WEIGHTS
        axis,n,width = allowed(v[:400],f[:400])
        info = dict(setup=g+1,mode=MODES[m],deg=STATIONS[a],arcs=n,width_deg=np.rad2deg(width))
        if not n:
            records.append((info,None))
            continue
        y = (x+classes(v,axis))%8
        baseline = (x+classes(v,np.angle(v[:400].mean())))%8
        assert np.array_equal(y[:400]!=x[:400],f[:400]!=0)
        train.append((x[:400],y[:400],f[:400]))
        records.append((info,(y[400:],baseline[400:],f[400:])))
    labs,summary = fit(train)
    summary.update(feasible=len(train),words=labs.tolist())
    out = []
    x = x[400:]
    for info,data in records:
        if data is not None:
            y,b,f = data
            loss,rank = test(labs,x,y,f)
            old,_ = test(labs,x,b,f)
            disagree = int(((x!=y)!=(f!=0)).sum())
            info.update(symbol_disagreement=disagree,bit_disagreement=loss,old=old,
                        rank=rank,symbol_pass=disagree<=6,bit_pass=loss<18)
        out.append(info)
    return out,summary


def run(create=False):
    plan()
    with np.load(SAMPLE) as f:
        out,assignment = study(f["symbols"],f["flags"])
    print(save("consistency",out,create).round(5).to_string(index=False))
    path = HERE/"assignment.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(assignment,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text())==assignment
    print(assignment)
    lock(create)


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    else:
        run("--create" in sys.argv)
