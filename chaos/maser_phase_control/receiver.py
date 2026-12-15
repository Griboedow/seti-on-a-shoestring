"""Signed spectral second differences in the recorded X,Y basis."""
import numpy as np
from capture import shift

W = 16
PILOT = 96
SCALE = np.pi/4
RECEIVERS = ('long','short')


def unit(x):
    return x/np.maximum(abs(x),1.e-24)


def three(c):
    q = unit(c)
    return q[...,:4]*q[...,8:]*q[...,4:8].conj()**2


def calibration(c):
    return three(c[:PILOT].mean(axis=0))


def sliding(c,zero,method):
    # All consecutive 16-integration windows. Timing selection uses only W3 A.
    y = c if method=='long' else three(c)
    s = np.cumsum(np.vstack((np.zeros((1,y.shape[1])),y)),axis=0)
    v = (s[W:]-s[:-W])/W
    q = three(v) if method=='long' else v
    q = q*zero.conj()
    return .5*np.angle(q.reshape(-1,2,2).sum(axis=1))


def forecast(c,method):
    angles = sliding(c,calibration(c),method)
    scores = []
    for offset in range(W):
        s,t = np.sin(2*angles[PILOT+offset::W]).T
        scores.append((s-s.mean())@(t-t.mean())/len(s))
    return dict(method=method,origin=int(np.argmax(scores)),covariance=float(max(scores)))


def location(stage,model):
    return (PILOT if stage=='A' else 0)+(model['origin']-shift(stage))%W


def direction(a,b,n):
    x = np.clip(a[:-n]/SCALE,-1.,1.)
    for _ in range(n):
        x = 1-2*x*x
    pred,actual = x>0,b[n:]>0
    p,q = pred.mean(),actual.mean()
    acc = np.mean(pred==actual)
    baseline = p*q+(1-p)*(1-q)
    return dict(steps=n,n=len(pred),predicted=int(pred.sum()),observed=int(actual.sum()),
                correct=int((pred==actual).sum()),accuracy=acc,chance=baseline,
                minority=min(p,q,1-p,1-q))


def agreement(a):
    return np.mean((a[:,0]>0)==(a[:,1]>0))


def assess(a,guard,hip,qualified):
    details = []
    for k in (1,2):
        for j in (0,1):
            details.append(dict(source=j,**direction(a[:,j],a[:,1-j],k)))
    one,two = [np.mean([r['accuracy'] for r in details if r['steps']==n]) for n in (1,2)]
    edge = min(np.mean([r['accuracy']-r['chance'] for r in details if r['steps']==n]) for n in (1,2))
    p = (a>0).mean(axis=0)
    minority = min(p.min(),1.-p.max(),min(r['minority'] for r in details))
    same = agreement(a)
    bg = max(guard,hip)
    passed = (qualified and len(a)>=55 and minority>=.20 and same>=.70 and same-bg>=.08
              and min(one,two)>=.60 and edge>=.05)
    return dict(n=len(a),agree=int(round(len(a)*same)),same=same,guard=guard,hip=hip,
                median_deg=np.median(np.rad2deg(abs(a))),minority=minority,one=one,two=two,
                min_gain=edge,qualified=qualified,passed=bool(passed)),details


def on_grid(c,zero,method,stage,model):
    return sliding(c,zero,method)[location(stage,model)::W]


def inspect(stage,model,d,zeros,qualified):
    method = model['method']
    a,b,h = [on_grid(c,z,method,stage,model) for c,z in zip(d,zeros,strict=True)]
    row,detail = assess(a,agreement(b),agreement(h),qualified)
    return dict(stage=stage,method=method,offset=location(stage,model),**row),detail,a
