"""Fit reference delay and scale on earlier displayed cells, then read later pulses."""
import sys
import numpy as np
import pandas as pd

from traces import VARIANTS, N, packet, plan, save


def center(x):
    return x-x.mean(axis=-1,keepdims=True)


def reference(y):
    # Every candidate offset stays within the command cell.
    s = np.lib.stride_tricks.sliding_window_view(y,140,axis=1)
    return center(s.transpose(1,0,2))


def nuisance(x,bank,k,zero=False):
    a,b = x[:k],bank[:,:k]
    xy = (a[None,:,:]*b).sum(axis=(1,2))
    yy = (b*b).sum(axis=(1,2))
    r = xy/np.sqrt(yy*(a*a).sum())
    i = 30 if zero else int(np.argmax(abs(r)))
    return i,xy[i]/yy[i],r[i]


def evaluate(x,y,k):
    a,b = x[k:],y[k:]
    corr = (a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum())
    return corr,1-((a-b)**2).sum()/(a*a).sum()


def decode(signal,bits,k):
    z = signal.reshape(len(bits),14,10).mean(axis=-1)
    u,v = [z[:k][bits[:k]==b].mean(axis=0) for b in (0,1)]
    dist = ((z[k:]-u)**2).sum(axis=-1)-((z[k:]-v)**2).sum(axis=-1)
    truth = bits[k:]
    conf = .5+.5*np.sign(dist)
    success = np.where(truth,conf,1-conf)
    by_label = [success[truth==b].mean() for b in [0,1]]
    diff = dist[truth,None]-dist[None,~truth]
    return dict(correct=success.sum(),recall=by_label[1],specificity=by_label[0],
                balanced=np.mean(by_label),auc=.5+.5*np.sign(diff).mean()),np.sign(dist),dist


def experiment(name,data,j):
    n = N[name]
    k = 2*n//5
    cmd = data[name+"_command"][j]
    label = cmd.max(axis=1)>(cmd.min()+cmd.max())/2
    assert all(0<a.sum()<len(a) for a in (label[:k],label[k:]))
    x = center(data[name+"_source"][j,:,30:170])
    bank = reference(data[name+"_receiver"][j])
    i,g,r = nuisance(x,bank,k)
    _,g0,_ = nuisance(x,bank,k,True)
    y = bank[i]
    corr = evaluate(x,y,k)[0]
    primary = x-g*y
    sup = evaluate(x,g*y,k)[1]
    methods = dict(source=x,receiver=bank[30],paired=primary,opposite=x+g*y,zero=x-g0*bank[30])
    if name=="d":
        methods["published"] = center(data[name+"_published"][j,:,30:170])
    rows = []
    cells = [dict(index=m+1,truth=int(label[m])) for m in range(k,n)]
    for method,s in methods.items():
        stats,signs,scores = decode(s,label,k)
        rows.append(dict(method=method,**stats))
        for row,d,t in zip(cells,signs,scores,strict=True):
            row[method] = int(d)
            row[method+"_score"] = t
    accuracy = rows[2]["balanced"]
    shifts = []
    for a in range(1,k):
        test = np.roll(bank[:,:k],a,axis=1)
        ix,gain,_ = nuisance(x,test,k)
        for b in range(1,n-k):
            other = np.vstack([test[ix],np.roll(bank[ix,k:],b,axis=0)])
            residual = x-gain*other
            wrong_corr,wrong_sup = evaluate(x,gain*other,k)
            val = decode(residual,label,k)[0]["balanced"]
            shifts.append(dict(fit_shift=a,read_shift=b,lag_ns=10*(ix-30),gain=gain,
                               suppression=wrong_sup,balanced=val))
    controls = pd.DataFrame(shifts)
    rank1 = int((controls.suppression>=sup).sum())
    rank2 = int((controls.balanced>=accuracy).sum())
    passes = (np.sign(corr)==(1 if name=="b" else -1) and abs(corr)>=.5 and
              sup>=.2 and rank1<=.05*len(shifts))
    passed_bits = (accuracy>=.8 and accuracy>=max(r["balanced"] for r in rows[:2])+.1
                   and rows[2]["auc"]>=.85 and rank2<=.05*len(shifts))
    summary = dict(train=k,ones_fit=int(label[:k].sum()),test=n-k,ones=int(label[k:].sum()),
                   lag_ns=10*(i-30),gain=g,train_r=r,test_r=corr,suppression=sup,
                   opposite=evaluate(x,-g*y,k)[1],zero=evaluate(x,g0*bank[30],k)[1],
                   comparisons=len(shifts),better_power=rank1,better_bits=rank2,
                   reference_pass=passes,bits_pass=passed_bits)
    return label,summary,rows,cells,shifts


def run(create=False,raw=False,fetch=False):
    data = packet(create,raw,fetch)
    groups = {name:[] for name in ("reference","decoding","decisions","shifts")}
    for name in N:
        first = None
        for j,method in enumerate(VARIANTS):
            labels,ref,rows,cells,shifts = experiment(name,data,j)
            if first is None:
                first = labels
            np.testing.assert_array_equal(labels,first)
            for dst,chunk in zip(groups.values(),([ref],rows,cells,shifts),strict=True):
                dst.extend(dict(panel=name,reduction=method,**r) for r in chunk)
    return {name:save(name,pd.DataFrame(rows),create) for name,rows in groups.items()}


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    if "--run" in sys.argv:
        outputs = run(True,fetch="--fetch" in sys.argv)
        for name in ["reference","decoding"]:
            df = outputs[name]
            print(df[df.reduction=="mean"].round(4).to_string(index=False))
