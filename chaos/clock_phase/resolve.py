"""Resolve the two candidate phases on discovery data and freeze the choice."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"line_polarization"
sys.path.insert(0,str(OLD))
import simulate as previous
import receiver as base
from survey import raw

INPUT = ["protocol.md","resolve.py","benchmark.py","../line_polarization/challenge.json",
         "../line_polarization/receiver.py","../line_polarization/simulate.py",
         "../line_polarization/survey.py"]


def pin(name,files,create=False):
    index = {}
    for key in files:
        b = (HERE/key).read_bytes()
        index[key] = raw.sha(b if key.endswith(".npz") else b.replace(b"\r\n",b"\n"))
    f = HERE/name
    if not f.exists() and create:
        f.write_bytes((json.dumps(index,indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == index


def save(name,df):
    f = HERE/(name+".csv")
    if not f.exists():
        df.to_csv(f,index=False,lineterminator="\n",float_format="%.13g")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=2.e-6)


def alternative(p,initial):
    w = initial["w"]
    o = (initial["origin"]+w//2)%w
    z,means,_ = base.contrast(p,w,o)
    left,s,right = np.linalg.svd(z,full_matrices=False)
    axes = np.stack((left[:,0],right[0]))
    if axes[0,np.argmax(abs(axes[0]))] < 0:
        axes *= -1
    return dict(w=w,origin=o,score=float(s[0]),axes=axes.tolist(),
                offsets=np.sum(axes*means,axis=1).tolist())


def resolve(data):
    i,p = base.channels(data,0)
    initial = base.train(p)
    other = alternative(p,initial)
    a,b = [base.metrics(i,p,m,0)["rho"] for m in (initial,other)]
    return dict(initial=initial,alternative=other,rho_initial=a,rho_alternative=b,
                changed=b>a,chosen=other if b>a else initial)


def extra(p,model,advance):
    w,o = model["w"],base.origin(model,advance)
    vec = [base.halves(v,w,o).mean(axis=1) for v in p]
    x,y = [v@a-b for v,a,b in zip(vec,model["axes"],model["offsets"])]
    q = max(abs(base.corr(vec[0][:,0],y)),abs(base.corr(vec[1][:,0],x)))
    total = x+y
    timer = max(abs(base.corr(total[:-k],total[k:])) for k in range(1,9))
    return dict(q=q,timer=timer,phase_only=(q<.20 and timer<.35))


def shift_check(p,model,advance,seed,score):
    rng = np.random.default_rng(seed)
    w = model["w"]
    shifts = rng.choice(np.arange(2*w+1,len(p[0])-2*w),size=199,replace=False)
    null = [dict(shift=int(k),edge=base.edge((p[0],np.roll(p[1],k,axis=0)),model,advance))
            for k in shifts]
    return int(sum(v["edge"]>=score for v in null)),null


def check(data,model,advance,off=None,seed=None):
    i,p = base.channels(data,0)
    r = base.metrics(i,p,model,advance)
    guards = base.controls(data,model,advance)
    if off is not None:
        guards.append(base.edge(base.channels(off,0)[1],model,advance))
    else:
        p1,p2 = base.channels(data,1)[1]
        guards += [base.edge((p[0],p2),model,advance),base.edge((p1,p[1]),model,advance)]
    n,null = (0,[]) if seed is None else shift_check(p,model,advance,seed,r["edge"])
    r.update(**base.powers(data),**{f"guard{j+1}":v for j,v in enumerate(guards)},
             control=max(abs(v) for v in guards),exceed=n,**extra(p,model,advance))
    r["passed"] = base.passes(r)
    r["strict"] = r["passed"] and r["phase_only"]
    return r,null
