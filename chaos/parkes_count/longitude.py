"""Rank a comparison of pulse longitudes separately in two frequency sums."""
import json
import hashlib
import sys

import numpy as np
import pandas as pd
from scipy.signal import correlate

from fold import samples,cached
from power import HERE,save,pin
from timing import rho

sys.path.insert(0,str(HERE.parent/"permutation"))
from ordering import BITS,POW,CODES,RULES,SECTIONS,blocks,span,ordinal
from reader import inspect
sys.path.pop(0)
H = [4,8,16]
DELTAS = np.unique(np.r_[0,np.outer(H,np.arange(8)-3.5).ravel()]).astype(int)


def lock(create=False):
    pin()
    rec = {p:hashlib.sha256((HERE/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in ["longitude.md","longitude.py","plan.json",
                     "../permutation/reader.py","../permutation/ordering.py"]}
    path = HERE/"longitude_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def peaks(x,weight,ds):
    # All required lags lie strictly inside the measured 385-bin segment.
    y = np.lib.stride_tricks.sliding_window_view(x[:3900],97,axis=1)
    f = np.einsum("ntck,k->ntc",y,weight,optimize=True)
    assert f.shape==(3900,289,2)
    result = []
    for d in ds:
        p = f[:,144-80-d:145+80-d]
        assert p.shape[1]==161
        result.append(p.argmax(axis=1)-80)
    return np.stack(result).astype(np.int16)


def word_bits(x):
    return ((x[:,:7,:]>x[:,7:8,:])*POW[None,:,None]).sum(axis=1)


def observe(arrays,create=False):
    summary,order,cal = [],[],[]
    for label,x in arrays.items():
        for i,k in enumerate(SECTIONS):
            u,v = x[i].T
            delta = np.abs(u-v)
            bits = word_bits(blocks(x,i,0))
            summary.append(dict(window=label,section=k,median_us=np.median(delta)*64,
                 rho=rho(u,v),within4=int((delta<=4).sum()),first_edge=int((abs(u)==80).sum()),
                 second_edge=int((abs(v)==80).sum()),n=len(u),words=len(bits),
                 same_word=int((bits[:,0]==bits[:,1]).sum())))
        for rule in RULES:
            a,r = inspect(x,rule,True)
            for dest,table in [(cal,a),(order,r)]:
                for t in table:
                    z = dict(window=label,rule=rule,**t)
                    z["first"],z["second"] = z.pop("parkes"),z.pop("fast")
                    dest.append(z)
    save("longitude_clock",pd.DataFrame(cal),create)
    return save("longitude",pd.DataFrame(summary),create),save("phase_rule",pd.DataFrame(order),create)


def command(data):
    a,b = samples(data)
    template = a[:800].mean(axis=0).sum(axis=1)
    w = np.maximum(0.,np.convolve(template,np.ones(9)/9.,"same"))
    w /= np.linalg.norm(w)
    w = w[144:241]
    p = peaks(a,w,DELTAS)
    ctrl = peaks(b,w,[0])[0].reshape(3,1300,2)
    # Independent correlation at the extremes and the unshifted profile.
    for j in [0,127,1299,2599,3899]:
        for q in range(2):
            c = correlate(a[j,:,q],w,mode="valid",method="direct")
            for r,d in enumerate(DELTAS):
                assert p[r,j,q]==c[64-d:225-d].argmax()-80
    return p,{"main":p[len(DELTAS)//2].reshape(3,1300,2),"control":ctrl}


def trials(peaktab,create=False):
    rows,words = [],[]
    for j in range(16):
        rng = np.random.default_rng(68321+j)
        messages = [rng.integers(128,size=162) for _ in range(3)]
        random_orders = [ordinal(rng.random((162,8))) for _ in range(3)]
        for family in RULES+["random"]:
            for h in H:
                delay = np.zeros((3,1300),dtype=int)
                for k,msg in enumerate(messages):
                    rank = random_orders[k] if family=="random" else CODES[family][msg]
                    delay[k,span(k,0)] = ((rank-3.5)*h).astype(int).ravel()
                code = np.searchsorted(DELTAS,delay.ravel())
                np.testing.assert_array_equal(DELTAS[code],delay.ravel())
                x = peaktab[code,np.arange(3900)].reshape(3,1300,2)
                for rule in RULES:
                    _,(b,c) = inspect(x,rule)
                    exact = b["phase"]==0
                    ok = b["passed"] and c["passed"]
                    rows.append(dict(placement=j,model=family,step=h,rule=rule,phase=b["phase"],
                         low_b=b["low"],low_c=c["low"],rank_b=b["rank"],rank_c=c["rank"],
                         threshold=b["threshold"] and c["threshold"],both=ok,exact=exact,hit=exact and ok))
                if family!="random":
                    for k in (1,2):
                        v = word_bits(blocks(x,k,0))
                        for q in range(2):
                            msg = messages[k]
                            words.append(dict(placement=j,model=family,step=h,section=SECTIONS[k],
                                 stream=q,words=len(msg),correct=int((v[:,q]==msg).sum()),
                                 bits=7*len(msg),errors=int((BITS[v[:,q]]!=BITS[msg]).sum())))
    df = save("phase_trials",pd.DataFrame(rows),create)
    w = save("phase_payload",pd.DataFrame(words),create)
    m = df.groupby(["model","step","rule"],sort=False,as_index=False).agg(
        n=("hit","size"),exact=("exact","sum"),both=("both","sum"),recovered=("hit","sum"))
    rates = w.groupby(["model","step"],sort=False,as_index=False)[["words","correct","bits","errors"]].sum()
    rates["word_accuracy"] = rates.correct/rates.words
    rates["bit_accuracy"] = 1-rates.errors/rates.bits
    return save("phase_recovery",m,create),save("phase_rates",rates,create)


def run(create=False):
    lock()
    tab,series = command(cached())
    return observe(series,create)+trials(tab,create)


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    else:
        for t in run(True):
            print(t.to_string(index=False))
