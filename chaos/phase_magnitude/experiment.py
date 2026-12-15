"""Cross-frequency forecasts of the next phase sign, with a fixed phase scale."""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
from dynamics import signals, predict, initial_control, check_partition

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"band_diversity"
PLAN = ["protocol.md","experiment.py","dynamics.py","../band_diversity/plan.json",
        "../band_diversity/code.json"]
INPUT = ["plan.json","../band_diversity/events.csv","../band_diversity/phase.npz"]


def pin(name,files,create=False):
    d = {}
    for key in files:
        b = (HERE/key).read_bytes()
        d[key] = hashlib.sha256(b if key.endswith(".npz") else b.replace(b"\r\n",b"\n")).hexdigest()
    f = HERE/name
    if not f.exists() and create:
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def save(stem,df):
    f = HERE/(stem+".csv")
    if not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=2.e-6,atol=1.e-10)


def sample():
    tab = pd.read_csv(SRC/"events.csv")
    with np.load(SRC/"phase.npz") as file:
        raw = file["z"]
    for day,t in tab[tab.k==12].groupby("mjd"):
        dt = t.reset_index(drop=True)
        a = raw[t.index]
        z = np.stack((a[:,:,::2].sum(axis=-1),a[:,:,1::2].sum(axis=-1)),axis=2)
        index = dt.groupby("frame").cumcount().to_numpy()
        groups = dt.groupby("frame").ngroup().to_numpy()
        assert index.max()<32 and np.all(np.diff(dt["index"])>0)
        yield int(day),groups,index,z


def evaluate(z,blank,g):
    records = []
    for steps in (1,2):
        ok = g[:-steps]==g[steps:]
        for j in (0,1):
            x = np.angle(z[:-steps,j][ok])
            y = z[steps:,1-j].imag[ok]>0
            pred = predict(x,steps)
            ctrl = predict(np.angle(blank[:-steps,j][ok]),steps)
            yt = blank[steps:,1-j].imag[ok]>0
            acc = np.mean(pred==y)
            ref = np.mean(ctrl==yt)
            px,py = np.mean(pred),np.mean(y)
            chance = px*py+(1-px)*(1-py)
            passed = (min(px,py,1.-px,1.-py)>=.20 and acc>=.60 and acc-ref>=.08
                      and acc-chance>=.05)
            records.append(dict(horizon=steps,direction=j,n=len(x),hits=int((pred==y).sum()),
                            predicted=int(pred.sum()),observed=int(y.sum()),blank=int((ctrl==yt).sum()),
                            same=float(np.mean((z[:,0].imag>0)==(z[:,1].imag>0))),
                            acc=acc,reference=ref,chance=chance,passed=bool(passed)))
    return records


def run():
    pin("plan.json",PLAN,True)
    pin("sources.json",INPUT,True)
    rows,sim = [],[]
    for day,g,idx,z in sample():
        tail,blank = z[:,0],z[:,1]
        rows.extend(dict(mjd=day,**r) for r in evaluate(tail,blank,g))
        for seed in range(32):
            for name,all_phi in signals(day,seed,int(g.max())+1).items():
                phase = np.exp(1j*all_phi[g,idx,None])
                for kind,t in (("ideal",np.repeat(phase,2,axis=1)),("measured",tail*phase)):
                    # Use the same observed blank for calibration in both experiments.
                    sim.extend(dict(mjd=day,seed=seed,generator=name,case=kind,**r)
                               for r in evaluate(t,blank,g))
    return pd.DataFrame(rows),pd.DataFrame(sim)


def summarize(t):
    m = t.groupby(["case","generator","seed","horizon"],as_index=False).agg(
        mean=("acc","mean"),minimum=("acc","min"),joint=("passed","all"))
    return m.groupby(["case","generator","horizon"],as_index=False).agg(
        n=("seed","size"),accuracy=("mean","mean"),worst=("minimum","mean"),passes=("joint","sum"))


if __name__=="__main__":
    check_partition(16)
    save("tolerance",pd.DataFrame([initial_control(n) for n in (4,8,12,16,20,24,32)]))
    a,b = run()
    c = summarize(b)
    for k,t in (("sky",a),("trials",b),("summary",c)):
        save(k,t)
    print(a.round(4).to_string(index=False),flush=True)
    print(c.round(4).to_string(index=False),flush=True)
