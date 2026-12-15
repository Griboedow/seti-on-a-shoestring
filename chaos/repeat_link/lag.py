"""A lag screen on uninterrupted binary tracks, with noncircular comparisons."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from scipy.fft import rfft, irfft, next_fast_len

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"qcl_bits"
PANELS = ("fig2b","fig3b","fig2d","fig2f","fig2h")
TOL = 1.e-10


def lock(create=False):
    items = ["protocol.md","lag.py","../qcl_bits/decisions.npz","../qcl_bits/fusion_lock.json"]
    rec = {}
    for key in items:
        data = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            data = data.replace(b"\r\n",b"\n")
        rec[key] = hashlib.sha256(data).hexdigest()
    f = HERE/"plan.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def save(name,rows,create=False):
    f = HERE/(name+".csv")
    x = pd.DataFrame(rows)
    if create and not f.exists():
        x.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(x,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=1.e-10)
    return x


def lag_list(n):
    assert n>=81
    return np.arange(16,min(128,n-64)+1)


def reorder(n,seed,rep=999):
    rng = np.random.default_rng(seed)
    ids = np.arange(n)
    blocks = np.split(ids,np.arange(8,n,8))
    return np.stack([np.concatenate([blocks[i] for i in rng.permutation(len(blocks))])
                     for _ in range(rep)])


def values(x):
    """Pearson on binary overlap counts, using an FFT only for integer coincidences."""
    n = x.shape[-1]
    p = lag_list(n)
    support = n-p
    fft_size = next_fast_len(2*n-1,real=True)
    spec = rfft(x,n=fft_size)
    common = np.rint(irfft(spec.real**2+spec.imag**2,n=fft_size)[...,p])
    pref = np.cumsum(x,axis=-1,dtype=float)
    a = pref[...,support-1]
    b = pref[...,[-1]]-pref[...,p-1]
    norm = np.sqrt(a*(support-a)*b*(support-b))
    return np.divide(np.sqrt(support)*(support*common-a*b),norm,
                     out=np.zeros_like(common),where=norm>0)


def test(x,perms,period=None):
    assert np.isin(x,[0,1]).all()
    z = values(x)
    lag = lag_list(len(x))
    i = np.flatnonzero(z>=z.max()-TOL)[0]
    runner = z.copy()
    runner[i] = -np.inf
    j = np.flatnonzero(runner>=runner.max()-TOL)[0]
    larger = 0
    for start in range(0,len(perms),250):
        ref = values(x[perms[start:start+250]]).max(axis=1)
        larger += int(np.sum(ref>=z[i]-TOL))
    rank = (1+larger)/(len(perms)+1)
    result = dict(n=len(x),ones=x.sum(),lag=lag[i],peak=z[i],runner=lag[j],second=z[j],
                  rank=rank,detected=rank<=.01)
    if period is not None:
        result.update(period=period,exact=lag[i]==period and rank<=.01,
                      true_score=z[lag==period][0])
    return result


def trials(rows,labels,period,order,perms,name):
    n = len(rows)
    err = rows[:,1:]^rows[:,0:1]
    rng = np.random.default_rng(88413+order)
    out = []
    for trial in range(32):
        word = rng.permutation(rows[:period,0])
        repeated = np.resize(word,n)
        mixed = np.concatenate([rng.permutation(word) for _ in range((n+period-1)//period)])[:n]
        for kind,bits in [("repeat",repeated),("shuffled",mixed)]:
            for j,channel in enumerate(labels[1:]):
                r = test(bits^err[:,j],perms,period)
                out.append(dict(panel=name,trial=trial,kind=kind,channel=channel,**r))
    return out


def run(create=False,full=False):
    lock()
    real,sim = [],[]
    with np.load(OLD/"decisions.npz") as f:
        labels = f["channels"].tolist()
        for i,k in enumerate(PANELS):
            period = 100 if k=="fig3b" else 50
            rows = f[k]
            perms = reorder(len(rows),87510+i)
            for name,bits in zip(labels,rows.T,strict=True):
                real.append(dict(panel=k,channel=name,**test(bits,perms,period)))
            if i<2 and full:
                sim.extend(trials(rows,labels,period,i,perms,k))
    data = save("observed",real,create)
    if full:
        save("sensitivity",sim,create)
    scenarios = pd.read_csv(HERE/"sensitivity.csv")
    summary = []
    for (p,ch),df in scenarios.groupby(["panel","channel"]):
        pos = df[df.kind=="repeat"].exact.sum()
        neg = df[df.kind=="shuffled"].detected.sum()
        summary.append(dict(panel=p,channel=ch,recovered=pos,false_alarms=neg,
                            useful=pos>=24 and neg<=2))
    return data,save("summary",summary,create)


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    if "--run" in sys.argv:
        real,summary = run(True,True)
        print(real.round(4).to_string(index=False))
        print(summary.to_string(index=False))
