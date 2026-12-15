"""Post hoc comparison of variance suppression and reconstruction in Figure 1d."""
import sys
import numpy as np
import pandas as pd

from traces import VARIANTS, packet, pin, save, plan
from reader import center, reference, nuisance

LIMIT = 497.00900268
K = 10


def lock(create=False):
    plan()
    pin("reconstruction_lock",["plan.json","displays.npz","positions.csv","reference.csv",
                              "decoding.csv","decisions.csv","shifts.csv","reconstruction.md",
                              "reconstruct.py"],create)


def predict(output,*arrays):
    v = np.stack([np.ones_like(output),*arrays],axis=-1)
    w = np.linalg.lstsq(v[:K].reshape(-1,v.shape[-1]),output[:K].ravel(),rcond=None)[0]
    return v@w,w


def r2(x,y):
    return 1-((x-y)**2).sum()/((y-y.mean())**2).sum()


def analyze(data,j):
    x,y,out,msg = [data["d_"+field][j] for field in ("source","receiver","published","command")]
    bits = msg.max(axis=1)>(msg.max()+msg.min())/2
    old = out.max(axis=1)>LIMIT
    expected,coef = predict(x,y)
    target,fitted = predict(out,x,y)
    features = {"source":x,"receiver":y,"difference":x-y,"sum":x+y,"variance":x-expected}
    estimates = {name:predict(out,v)[0] for name,v in features.items()}
    estimates.update(free=target,published=out)
    s = slice(30,170)
    a = center(x[:,s])
    bank = reference(y)
    i,g,_ = nuisance(a,bank,K)
    residual = a-g*bank[i]
    inner = predict(out[:,s],residual)[0]
    scores = []
    summary = dict(variance_slope=coef[1],offset=fitted[0],red=fitted[1],cyan=fitted[2],
                   ratio=fitted[2]/fitted[1],shifted_inner=r2(inner[K:],out[K:,s]))
    rows = []
    for name,p in estimates.items():
        guess = p.max(axis=1)>LIMIT
        summary[name+"_inner"] = r2(p[K:,s],out[K:,s])
        summary[name+"_full"] = r2(p[K:],out[K:])
        for tag,u in [("train",slice(K)),("test",slice(K,None)),("all",slice(None))]:
            rows.append(dict(method=name,part=tag,n=len(bits[u]),ones=bits[u].sum(),
                             disagreements=(guess[u]!=old[u]).sum(),errors=(guess[u]!=bits[u]).sum(),
                             missed=(~guess[u]&bits[u]).sum(),extra=(guess[u]&~bits[u]).sum()))
    for t,b in enumerate(bits):
        scores.append(dict(index=t+1,truth=int(b),**{name:z[t].max()-LIMIT for name,z in estimates.items()}))
    return summary,rows,scores


def run(create=False):
    lock()
    data = packet()
    results,tables,peaks = [],[],[]
    for j,name in enumerate(VARIANTS):
        summary,rows,scores = analyze(data,j)
        results.append(dict(reduction=name,**summary))
        tables.extend(dict(reduction=name,**r) for r in rows)
        peaks.extend(dict(reduction=name,**r) for r in scores)
    return [save(n,pd.DataFrame(df),create) for n,df in
            [("fit",results),("threshold",tables),("peaks",peaks)]]


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    fit,scores,_ = run("--create" in sys.argv)
    print(fit.iloc[0].to_string())
    print(scores[scores.reduction=="mean"].to_string(index=False))
