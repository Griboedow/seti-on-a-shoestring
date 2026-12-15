"""Exact finite-record decision bounds, held-out tables and clocked replay."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PANELS = ("fig2b","fig2d","fig2f","fig2h","fig3b")


def lock(create=False):
    items = ["fusion.md","fusion.py","decisions.npz","paths.npz","audit.json"]
    rec = {}
    for item in items:
        b = (HERE/item).read_bytes()
        if not item.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        rec[item] = hashlib.sha256(b).hexdigest()
    f = HERE/"fusion_lock.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def save(name,rows,create):
    f = HERE/("fusion_"+name+".csv")
    df = pd.DataFrame(rows)
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,check_exact=False,
                                  rtol=1.e-10,atol=1.e-10)
    return df


def context(data,k):
    src = 2*data[:,1]+data[:,2]
    grid = np.lib.stride_tricks.sliding_window_view(src,2*k+1)
    ix = grid@(4**np.arange(2*k,-1,-1))
    return ix,data[k:len(data)-k,0],data[k:len(data)-k,3]


def table(ix,t,n):
    # Rows are observations. Columns are counts given command zero or one.
    a = np.bincount(2*ix+t,minlength=2*n).reshape(n,2)
    assert a.sum()==len(t) and a.sum(axis=0).min()>0
    count = a[:,1]>a[:,0]
    bal = a[:,1]*a[:,0].sum()>a[:,0]*a[:,1].sum()
    return a,count,bal


def metrics(truth,pred):
    errors = int((truth!=pred).sum())
    recall = np.mean(pred[truth==1]==1)
    specificity = np.mean(pred[truth==0]==0)
    return errors,.5*(recall+specificity)


def enumerate_maps(ix,t,coded):
    lookup = np.arange(16)[:,None]>>np.arange(4)&1
    errors,balanced,discord = [],[],[]
    for q in lookup:
        e,b = metrics(t,q[ix])
        errors.append(e)
        balanced.append(b)
        discord.append(np.sum(q[ix]!=coded))
    return min(errors),max(balanced),min(discord)


def bounds(data,k):
    ix,t,d = context(data,k)
    n = 4**(1+2*k)
    a,u,v = table(ix,t,n)
    out = table(ix,d,n)[0]
    emin = int(a.min(axis=1).sum())
    bmax = (a/a.sum(axis=0)).max(axis=1).sum()/2
    distance = int(out.min(axis=1).sum())
    assert emin==metrics(t,u[ix])[0]
    np.testing.assert_allclose(bmax,metrics(t,v[ix])[1])
    if not k:
        np.testing.assert_allclose([emin,bmax,distance],enumerate_maps(ix,t,d))
    errors,balanced = metrics(t,d)
    return dict(radius=k,n=len(t),ones=t.sum(),contexts=(a.sum(axis=1)>0).sum(),
                singletons=(a.sum(axis=1)==1).sum(),min_errors=emin,max_balanced=bmax,
                min_disagreements=distance,difference_errors=errors,difference_balanced=balanced,
                accuracy_gain=(emin-errors)/len(t),balanced_gain=balanced-bmax),a,out


def transfer(data,k):
    first,second = np.split(data,[len(data)//2])
    for name,tr,te in [("forward",first,second),("reverse",second,first)]:
        keys,labels,_ = context(tr,k)
        a,u,v = table(keys,labels,4**(1+2*k))
        ix,t,d = context(te,k)
        yield dict(radius=k,direction=name,n=len(t),unknown=(a[ix].sum(axis=1)==0).sum(),
                   errors=metrics(t,u[ix])[0],balanced=metrics(t,v[ix])[1],
                   difference_errors=metrics(t,d)[0],difference_balanced=metrics(t,d)[1])


def periodic(data,period):
    t,tx,rx,d = data.T
    idx = np.arange(period,len(t))
    return dict(period=period,n=len(idx),ones=t[idx].sum(),
                cycle_errors=(t[idx%period]!=t[idx]).sum(),
                delayed_difference_errors=(d[idx-period]!=t[idx]).sum(),
                difference_errors=(d[idx]!=t[idx]).sum(),
                source_errors=(tx[idx]!=t[idx]).sum(),receiver_errors=(rx[idx]!=t[idx]).sum())


def run(create=False):
    lock()
    rows,counts,held,clocks = [],[],[],[]
    with np.load(HERE/"decisions.npz") as f:
        assert f["channels"].tolist()==["original","transmitter","receiver","difference"]
        for p in PANELS:
            z = f[p].astype(np.int64)
            assert np.isin(z,[0,1]).all()
            for k in range(3):
                r,a,b = bounds(z,k)
                rows.append(dict(panel=p,**r))
                held.extend(dict(panel=p,**v) for v in transfer(z,k))
                if not k:
                    for j in range(4):
                        counts.append(dict(panel=p,red=j//2,cyan=j%2,zeros=a[j,0],ones=a[j,1],
                                           difference_zeros=b[j,0],difference_ones=b[j,1]))
            clocks.append(dict(panel=p,**periodic(z,100 if p=="fig3b" else 50)))
    return {name:save(name,v,create) for name,v in
            [("bounds",rows),("counts",counts),("transfer",held),("clocks",clocks)]}


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    outputs = run("--create" in sys.argv)
    for k in ("bounds","clocks"):
        print(outputs[k].round(4).to_string(index=False))
