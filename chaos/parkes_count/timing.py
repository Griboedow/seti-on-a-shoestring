"""Audit the chronology of the digitized pulse lists against an independent reduction."""
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from fold import cached,amplitudes,NTEST,SEAM
from power import HERE,save

sys.path.insert(0,str(HERE.parent/"paired_pulses"))
import words
sys.path.pop(0)


def vec(x):
    y = rankdata(x,axis=-1)
    y -= y.mean(axis=-1,keepdims=True)
    return y/np.linalg.norm(y,axis=-1,keepdims=True)


def rho(x,y):
    return float(vec(x)@vec(y))


def candidates(a,printed):
    x = np.lib.stride_tricks.sliding_window_view(a,800)[:len(a)-NTEST+1]
    strength = vec(x)@vec(printed[:800])
    k = int(strength.argmax())
    return k,pd.DataFrame(dict(start=np.arange(len(x)),rho=strength,chosen=np.arange(len(x))==k))


def decisions(data,create=False):
    a,b = amplitudes(data)
    original,_ = words.source()
    p = original.reshape(NTEST,2)
    k,curve = candidates(a.sum(axis=1),p[:,0])
    save("offset",curve,create)
    raw = a[k:k+NTEST]
    ctrl = b[k:k+NTEST].sum(axis=1)
    full = raw.sum(axis=1)
    seam = int(np.searchsorted(data["centers"][k:k+NTEST],SEAM))
    rows,lagrows,ref = [],[],[]
    for name,i,j in [("A",0,1300),("B",1300,2600),("C",2600,3900),("after",seam,3900)]:
        if j-i<20:
            continue
        s = slice(i,j)
        for t,who in enumerate(("parkes","fast")):
            z = p[s,t]
            q = full[s]
            lags = np.arange(-5,6)
            v = np.array([rho(q[5+h:len(q)-5+h],z[5:-5]) for h in lags])
            best = int(lags[v.argmax()])
            lagrows.extend(dict(section=name,source=who,lag=h,rho=u) for h,u in zip(lags,v))
            r = dict(full=rho(q,z),first=rho(raw[s,0],z),second=rho(raw[s,1],z),control=rho(ctrl[s],z))
            ok = r["full"]>=.7 and min(r["first"],r["second"])>=.55 and abs(r["control"])<=.15 and best==0
            rows.append(dict(section=name,source=who,start=i,n=j-i,**r,lag=best,passed=ok))
        if name in "BC":
            du = full[s]>np.median(full[:1300])
            dv = p[s,1]>np.median(p[:1300,1])
            u = full[s][:1296].reshape(-1,8).argmax(axis=1)
            v = p[s,1][:1296].reshape(-1,8).argmax(axis=1)
            ref.append(dict(section=name,n=j-i,median_agree=int((du==dv).sum()),words=len(u),
                            maxima=int((u==v).sum()),passed=(u==v).mean()>=.90))
    save("lags",pd.DataFrame(lagrows),create)
    return (curve.sort_values("rho",ascending=False).head(3),
            save("agreement",pd.DataFrame(rows),create),save("reference",pd.DataFrame(ref),create))


if __name__=="__main__":
    for df in decisions(cached(),True):
        print(df.to_string(index=False))
