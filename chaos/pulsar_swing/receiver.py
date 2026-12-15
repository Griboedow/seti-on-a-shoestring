"""Use the published causal tracker separately per pulse and aggregate within-pulse scores."""
import sys
import numpy as np
from reduce import N, NT, PULSES, HERE

sys.path.insert(0,str(HERE.parent/"sector_track"))
import tracker

SEG = {"A":slice(16,48),"B":slice(48,80)}
METHODS = ("longitude","affine","static")
M = 2


def box(z):
    """Centered sum of up to nine cells without circular wrap."""
    a = np.pad(z,[(0,0)]*(z.ndim-1)+[(5,4)]).cumsum(axis=-1)
    return a[...,9:]-a[...,:-9]


def padded(z):
    return np.concatenate([z,np.zeros_like(z[...,:1])],axis=-1)


def total(z):
    return z.sum(axis=(-2,-1))


def count(w):
    s = w.sum(axis=1)
    return dict(cells=int(np.count_nonzero(w)),pulses=int(np.count_nonzero(s)),
                effective=tracker.effective(w.ravel()),max_share=float(s.max()/(s.sum() or 1.)))


def phase_span(x,w):
    """Relative PA diagnostic, independent of the D-based receiver."""
    averages = {}
    ranges = dict(train=slice(0,NT),**SEG)
    for key,s in ranges.items():
        v = box(w[s])
        ok = (v>0).sum(axis=0)>=4
        y = np.exp(1j*np.angle(x[s]))
        angle = np.angle(box((w[s,None]*y).sum(axis=0)))
        averages[key] = (ok,angle)
    rows = []
    train_ok,train = averages["train"]
    for k in SEG:
        valid,angle = averages[k]
        good = valid&train_ok
        edges = np.diff(np.r_[False,good,False].astype(int))
        lo,hi = np.flatnonzero(edges==1),np.flatnonzero(edges==-1)
        p,q = (int(lo[np.argmax(hi-lo)]),int(hi[np.argmax(hi-lo)])) if len(lo) else (0,0)
        for j in (0,1):
            t,z = train[j,p:q],angle[j,p:q]
            row = dict(group=k,side=j,first=p,stop=q,length=q-p,qualified=False)
            if q>p:
                relative = np.rad2deg(np.unwrap(z))/2
                fixed = np.angle(np.exp(1j*t).sum())
                row.update(span=float(np.ptp(relative)),
                           central=float(np.ptp(np.percentile(relative,[5,95]))),
                           transfer=float(np.cos(z-t).mean()),static=float(np.cos(z-fixed).mean()))
                row["qualified"] = q-p>=64 and row["span"]>=30 and row["transfer"]>=.90
            rows.append(row)
    return rows,averages


class Match:
    def __init__(self,w):
        assert w.shape==(len(PULSES),N)
        self.w = w
        self.pair = np.minimum(w[:,:-1],w[:,1:])
        self.prior = [tracker.previous(s) for s in w]
        ok = (box(padded(self.pair[:NT]))>0).sum(axis=0)>=4
        self.template = ok&np.r_[ok[1:],False]
        loc = np.stack([r["good"] for r in self.prior])
        self.selected = loc&self.template
        self.exposure = {}
        self.support = {}
        for k,s in SEG.items():
            x,flags = w[s],self.selected[s]
            pair = self.pair[s]
            weights = [x*flags,pair*flags[:,:-1],
                       np.minimum(pair[:,:-1],x[:,2:])*flags[:,:-2],
                       pair*flags[:,:-1]*flags[:,1:]]
            self.support[k] = weights
            totals = [count(v) for v in weights]
            eligible = all(t["effective"]>=32-1e-9 and t["pulses"]>=8 and t["max_share"]<=.25+1e-12
                           for t in totals)
            self.exposure[k] = dict(eligible=eligible,active=count(x),
                causal=count(x*loc[s]),matched=dict(zip(("single","pair","triple","change"),totals)),
                affine_ticks=int(np.count_nonzero(weights[0]*np.stack([r["fit"] for r in self.prior[s]]))))

    def predict(self,d):
        # Shape of d is trials, rotations, frequency sets, ticks minus one.
        raw = (self.pair[None,:NT,None]*d[:,:NT]).sum(axis=1,keepdims=True)
        a = np.angle(box(padded(raw)))
        b = padded(np.angle(np.exp(1j*np.diff(a,axis=-1))))
        yield "longitude",a,b
        q = [tracker.forecast(d[:,j],self.w[j],N//2)["affine"] for j in range(len(PULSES))]
        yield "affine",*(np.stack(v,axis=1) for v in zip(*q))
        fixed = np.angle(raw.sum(axis=-1,keepdims=True))
        yield "static",np.broadcast_to(fixed,a.shape),np.zeros_like(a)

    def evaluate(self,y,truth=None):
        if y.ndim==3:
            y = y[None]
        assert y.shape[1:]==(len(PULSES),2,N)
        z = np.exp(1j*M*y)
        d = z[...,:-1]**2*z[...,1:].conj()
        e = z[...,:-2]**4*z[...,2:].conj()
        scores = {}
        for method,a,b in self.predict(d):
            axis = a+b
            r = z*np.exp(-1j*axis)
            one = d*np.exp(-1j*a[...,:-1])
            two = e*np.exp(-1j*(3*a+b)[...,:-2])
            change = tracker.changes(y,M,axis)
            rows = {}
            for k,s in SEG.items():
                v,m,n,h = self.support[k]
                def avg(x,wt):
                    return (x[:,s]*wt[None,:,None]).sum(axis=(1,3))/(wt.sum() or 1.)
                p = avg(one.real,m).min(axis=1)
                q = avg(two.real,n).min(axis=1)
                spread = np.maximum.reduce([abs(avg(r**order,v)).max(axis=1) for order in (1,2,4)])
                high = max(.25,2.3/np.sqrt(self.exposure[k]["matched"]["single"]["effective"] or 1.))
                x = change[:,s]
                prob = (x*h[None,:,None]).sum(axis=(1,3))/(h.sum() or 1.)
                agree = total((x[:,:,0]==x[:,:,1])*h)/(h.sum() or 1.)
                chance = prob.prod(axis=1)+(1-prob).prod(axis=1)
                largest = np.maximum(prob,1-prob).max(axis=1)
                label = (agree>=.70-1e-12)&(agree-chance>=.15-1e-12)&(largest<=.75+1e-12)
                passed = self.exposure[k]["eligible"]&(p>=.35)&(q>=.18)&(spread<=high)&label
                rows[k] = dict(one=p,two=q,spread=spread,agreement=agree,expected=chance,
                               largest=largest,labels=label,passed=passed)
                if truth is not None:
                    steps = np.diff(truth[:,s],axis=-1)%M
                    right = (x==steps).all(axis=2)
                    rows[k]["correct"] = total(right*h)/(h.sum() or 1.)
                    rows[k]["available"] = total(right*(h>0))/h.size
            scores[method] = rows
        return scores


def joint(scores,method):
    return scores[method]["A"]["passed"]&scores[method]["B"]["passed"]
