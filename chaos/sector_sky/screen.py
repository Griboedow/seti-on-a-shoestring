"""Frozen grid, two independent axes and one integer alignment from each visit's first block."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"repeat_sky"))
import phases
sys.path.pop(0)
sys.path.insert(0,str(HERE.parent/"sector_reference"))
import angles
sys.path.pop(0)

TARGETS = phases.TARGETS[1:]
MODES = ("ideal","quarter","full","zero","different","independent","counter")
N = 24


def pin(name,files,create=False):
    rec = {}
    for k in files:
        b = (HERE/k).read_bytes()
        if not k.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        rec[k] = hashlib.sha256(b).hexdigest()
    f = HERE/(name+".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def plan(create=False):
    phases.plan()
    pin("plan",["protocol.md","screen.py","experiment.py","../repeat_sky/phases.py",
                "../repeat_sky/plan.json","../repeat_sky/linear.npz","../sector_reference/angles.py",
                "../sector_reference/limits.md"],create)


def save(name,rows,create=False):
    f = HERE/(name+".csv")
    df = pd.DataFrame(rows)
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=2.e-10,rtol=2.e-10)
    return df


def inputs(target):
    rows = phases.record(phases.TARGETS.index(target))
    out = {}
    for stage,x,others in rows:
        assert np.iscomplexobj(x) and np.all(abs(x)>0)
        out.setdefault("sky",[]).append((stage,x))
        for j,r in enumerate(others):
            if np.iscomplexobj(r):
                assert np.all(abs(r)>0)
                out.setdefault(f"control{j+1}",[]).append((stage,r))
    return out


def bounds(n):
    k = (2*n)//5
    pieces = np.array_split(np.arange(k,n),3)
    return (0,k,*(int(t[-1])+1 for t in pieces))


def counts(v,m):
    r = np.arange(len(v))[:,None]*m+v
    return np.bincount(r.ravel(),minlength=len(v)*m).reshape(len(v),m)


def compare(y,axis,m):
    # Axes trial, group and time. Resolve the integer ambiguity with early labels.
    k = bounds(y.shape[-1])[1]
    a,b = (np.floor((m*y-axis[...,None])/angles.TAU).astype(int)%m).transpose(1,0,2)
    shift = counts((a[:,:k]-b[:,:k])%m,m).argmax(axis=1)
    a,b = a[:,k:],(b[:,k:]+shift[:,None])%m
    pa,pb = counts(a,m)/a.shape[1],counts(b,m)/b.shape[1]
    same = (a==b).mean(axis=1)
    base = (pa*pb).sum(axis=1)
    largest = np.maximum(pa.max(axis=1),pb.max(axis=1))
    ok = (same>=.7)&(same-base>=.15-1.e-12)&(largest<=.75)
    return dict(shift=shift,agreement=same,expected=base,largest=largest,labels=ok)


def measure(y):
    n,channels,t = y.shape
    assert channels==2
    r = angles.scan(y.reshape(n*2,t),bounds(t))
    margins = np.minimum.reduce([r["one"]-.35,r["two"]-.18,.25-r["width"]])
    worst = margins.reshape(n,2,4,16).min(axis=1)
    detail = dict(early=worst[:,0,1:],margin=worst.min(axis=1)[:,1:],
                  angular=worst.min(axis=1)[:,1:]>=0)
    axis = r["axis"].reshape(n,2,16)
    labels = [compare(y,axis[:,:,m-1],m) for m in range(2,17)]
    for name in labels[0]:
        detail[name] = np.stack([d[name] for d in labels],axis=1)
    detail["both"] = detail["angular"]&detail["labels"]
    return detail


def choose(early):
    a = early>=0
    return np.where(a.any(axis=1),a.argmax(axis=1)+2,0)


def control(target):
    tracks = inputs(target)
    truth,alignment = [],[]
    flags = np.zeros(15,bool)
    selected = 0
    for name,rows in [*tracks.items(),("reverse",[(s,v[::-1]) for s,v in tracks["sky"]])]:
        all_ok = []
        for j,(stage,x) in enumerate(rows):
            r = measure(np.angle(x.T[None]))
            if name=="sky" and j==0:
                selected = int(choose(r["early"])[0])
            for m in range(2,17):
                truth.append(dict(target=target,track=name,stage=stage,n=len(x),m=m,
                                  **{k:v[0,m-2] for k,v in r.items()}))
            all_ok.append(r["both"][0])
            alignment.append(dict(target=target,track=name,stage=stage,n=len(x),
                                  first=(r["early"]>=0).sum(),angular=r["angular"].sum(),
                                  joint=r["both"].sum()))
        passed = np.logical_and.reduce(all_ok)
        if name=="sky":
            nominal = passed
        elif name=="reverse":
            reverse = passed
        else:
            flags |= passed
    summary = dict(target=target,chosen=selected,orders=nominal.sum(),reversed=reverse.sum(),
                   control=flags.sum(),accepted=bool(selected and
                   (nominal&~reverse&~flags)[selected-2]))
    return truth,alignment,summary,flags
