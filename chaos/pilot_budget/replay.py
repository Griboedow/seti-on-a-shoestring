"""Paired pilot budgets on two previously recorded samples of B1937+21."""
from pathlib import Path
import json
import sys
import hashlib
import numpy as np
import pandas as pd
HERE = Path(__file__).resolve().parent
AGE = HERE.parent/"reference_age"
TAIL = HERE.parent/"differential_tail"
sys.path.insert(0,str(AGE))
import filters
from cache import DATES, FREQS

POLICY = ("regular","bright","dim")
BUDGET = (2,4,8,12,16,24)
PARTS = {"initial":(AGE,256,2304),"later":(TAIL,2560,640)}
INPUT = ["protocol.md","replay.py","../reference_age/filters.py","../reference_age/layout.csv",
         "../differential_tail/layout.csv","../reference_age/plan.json","../differential_tail/plan.json"]
LOCK = ["plan.json","initial.csv","initial_summary.csv","choice.json"]


def pin(name,files,create=False):
    d = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
         for k in files}
    f = HERE/name
    if not f.exists() and create:
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert json.loads(f.read_text())==d


def save(name,table):
    path = HERE/(name+".csv")
    if not path.exists():
        table.to_csv(path,index=False,lineterminator="\n",float_format="%.15g")
    pd.testing.assert_frame_equal(table,pd.read_csv(path),check_dtype=False,
                                  check_exact=False,rtol=2.e-6,atol=2.e-8)


def inputs(part,day):
    path,first,count = PARTS[part]
    layout = pd.read_csv(path/"layout.csv")
    d = layout[layout.mjd==day].copy()
    assert d["index"].tolist()==list(range(first,first+count))
    samples = []
    for freq in FREQS:
        with np.load(path/"scratch"/f"{day}_{freq}.npz") as f:
            if part=="initial":
                t,x = f["t"][first:first+count],f["x"][first:first+count]
            else:
                t,x = f["t"][1:-1],f["x"]
            np.testing.assert_allclose(t,d["utc_s" if part=="initial" else "utc"],atol=1.e-7,rtol=0.)
            samples.append(x)
    return t,np.stack(samples,axis=2),~d.excluded.to_numpy()


def select(idx,brightness,ok,k,policy):
    n = len(idx)
    if n<k:
        return np.array([],int)
    if policy=="regular" or idx[0]<32:
        return idx[np.floor((np.arange(k)+.5)*n/k).astype(int)]
    selected = []
    for j,i in enumerate(idx):
        if len(selected)==k:
            break
        prev = np.flatnonzero(ok[:i])[-32:]
        high = policy=="bright"
        threshold = np.quantile(brightness[prev],1.-k/32 if high else k/32)
        enough = brightness[i]>=threshold if high else brightness[i]<=threshold
        if n-j==k-len(selected) or (len(prev)>=8 and enough):
            selected.append(i)
    assert len(selected)==k
    return np.array(selected)


def roles(power,ok,k,policy):
    ix = [np.flatnonzero(ok[i:i+32])+i for i in range(0,len(ok),32)]
    pilot = [select(z,power,ok,k,policy) for z in ix]
    for j in range(1,len(ix)):
        if min(len(ix[j]),len(ix[j-1]))<max(BUDGET):
            continue
        yield j,pilot[j-1],ix[j],np.isin(ix[j],pilot[j])


def packed(ix,origin):
    return int(np.sum(np.left_shift(1,ix-origin)))


def unpacked(code):
    return np.flatnonzero((int(code)>>np.arange(32))&1)


def compute(j,train,idx,pilot,x,t):
    assert max(train)<min(idx)
    h = filters.matched(x[train].astype(complex))
    test = x[idx].astype(complex)
    v = filters.projections(test,h)
    y = filters.ordinary(v).real
    randomized = np.random.default_rng([5258,j]).choice([-1,1],size=len(idx))
    perturbed = test.copy()
    perturbed[:,1] *= randomized[:,None,None,None]
    z = filters.ordinary(filters.projections(perturbed,h)).real
    np.testing.assert_allclose(y[:,0],z[:,0]*randomized,rtol=1.e-7,atol=1.e-7)
    a = y[:,0]>0
    b = y[:,1]>0
    return dict(train=packed(train,(j-1)*32),test=packed(idx,j*32),
                reserved=packed(idx[pilot],j*32),positive=packed(idx[a],j*32),
                blank=packed(idx[b],j*32),age=float(np.mean(t[idx]-t[train[-1]])),
                n=len(idx),used=int((~pilot).sum()),hits=int(a[~pilot].sum()),
                empty=int(b[~pilot].sum()),all_hits=int(a.sum()))


def schedule(part,day,t,x,ok):
    power = (abs(x[:,0].astype(complex))**2).sum(axis=(1,2,3))
    rows = []
    for k in BUDGET:
        for policy in POLICY:
            for j,tr,idx,pilot in roles(power,ok,k,policy):
                result = compute(j,tr,idx,pilot,x,t)
                rows.append(dict(mjd=day,frame=j,k=k,policy=policy,**result))
    return pd.DataFrame(rows),power


def summary(df):
    g = df.groupby(["mjd","k","policy"],as_index=False)
    t = g.agg(frames=("frame","size"),n=("n","sum"),used=("used","sum"),hits=("hits","sum"),
              empty=("empty","sum"),all_hits=("all_hits","sum"),age=("age","median"))
    t["acc"] = t.hits/t.used
    t["all_acc"] = t.all_hits/t.n
    t["gain"] = (t.hits-t["empty"])/t.used
    t["net"] = (2*t.hits-t.used)/(32*t.frames)
    t["passed"] = (t.acc>=.60)&(t.gain>=.08)
    return t


def choose(t):
    q = t[t.policy=="regular"].groupby("k",as_index=False).agg(
        both=("passed","all"),minimum=("net","min"))
    best = q.sort_values(["both","minimum","k"],ascending=[False,False,True]).iloc[0]
    return dict(k=int(best.k),qualified=bool(best.both))


def run(part):
    pin("plan.json",INPUT,part=="initial")
    if part=="later":
        pin("lock.json",LOCK)
    frames,powers = [],[]
    for day in DATES:
        t,x,ok = inputs(part,day)
        table,amplitude = schedule(part,day,t,x,ok)
        frames.append(table)
        powers.append(pd.DataFrame(dict(mjd=day,utc=t,ok=ok,brightness=amplitude)))
        del x
    df = pd.concat(frames,ignore_index=True)
    s = summary(df)
    save(part,df)
    save(part+"_prompts",pd.concat(powers,ignore_index=True))
    save(part+"_summary",s)
    f = HERE/"choice.json"
    if part=="initial":
        best = choose(s)
        if not f.exists():
            f.write_bytes((json.dumps(best,indent=2)+"\n").encode())
        assert best==json.loads(f.read_text())
        pin("lock.json",LOCK,True)
    frozen = json.loads(f.read_text())
    print(part,frozen,flush=True)
    print(s[(s.policy=="regular")|(s.k==frozen["k"])].round(4).to_string(index=False),flush=True)


if __name__=="__main__":
    for key in sys.argv[1:]:
        assert key in PARTS
        run(key)
