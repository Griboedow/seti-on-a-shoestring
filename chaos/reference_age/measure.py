"""Age-binned outcomes on identical pulse identities and a blind two-band screen."""
import itertools
import numpy as np
import pandas as pd
import filters as f

BINS = (0.,10.,30.,60.,90.,np.inf)
LABELS = ("0-10","10-30","30-60","60-90","90+")


def blocks(e):
    return e.groupby(["mjd","group","section"],sort=True).indices


def paired(e,z):
    pairs = []
    for _,v in blocks(e).items():
        pairs.extend(zip(v[::2],v[1::2]))
    i,j = np.array(pairs).T
    out = e.iloc[j][["mjd","group","section","age","local"]].reset_index(drop=True)
    out["first"],out["second"] = e["index"].to_numpy()[i],e["index"].to_numpy()[j]
    for key in ("fresh","stale","power"):
        x = z[key]
        a = x[i]-x[j]
        b = f.contrast(a[:,:1],a[:,1:])
        out[key],out[key+"_blank"] = b[:,0],b[:,1]
        if key!="power":
            u = x/np.maximum(abs(x),1.e-14)
            d = u[i]-u[j]
            out[key+"_phase"] = f.contrast(d[:,:1],d[:,1:])[:,0]
    return out


def counts(e,p):
    rows = []
    for date,df in e.groupby("mjd"):
        dq = p[p.mjd==date]
        for lo,hi,label in zip(BINS,BINS[1:],LABELS):
            x = df[(df.age>=lo)&(df.age<hi)]
            t = dq[(dq.age>=lo)&(dq.age<hi)]
            row = dict(mjd=date,age_bin=label,n=len(x),groups=x.group.nunique(),pairs=len(t))
            for k in ("fresh","stale","fresh_blank","stale_blank"):
                row[k] = int(x[k].sum())
            for k in ("fresh","stale","fresh_phase","stale_phase","power","fresh_blank","stale_blank"):
                row["pair_"+k] = int(t[k].sum())
            rows.append(row)
    return pd.DataFrame(rows)


def forecast(e):
    rows,groups = [],[]
    for date,x in e.groupby("mjd"):
        a = x[x.local<10]
        b = x[x.age>=30]
        d = (b.fresh-b.stale).groupby(b.group).sum().reindex(range(12),fill_value=0)
        for k,r in d.items():
            groups.append(dict(mjd=date,group=k,n=int((b.group==k).sum()),difference=int(r)))
        flips = np.array(list(itertools.product((-1,1),repeat=12)))
        exceed = int(np.sum((flips@d.to_numpy())>=d.sum()))
        ok = len(a)>=64 and a.fresh.mean()>=.65 and (a.fresh-a.fresh_blank).mean()>=.10
        gains = len(b)>=64 and d.sum()>=.10*len(b)
        rows.append(dict(mjd=date,recent=len(a),recent_hits=int(a.fresh.sum()),
                         recent_blank=int(a.fresh_blank.sum()),recent_pass=bool(ok),
                         old=len(b),fresh_hits=int(b.fresh.sum()),stale_hits=int(b.stale.sum()),
                         gain=d.sum()/max(1,len(b)),flips=exceed,tail=exceed/4096,age_pass=bool(gains)))
    return pd.DataFrame(rows),pd.DataFrame(groups)


def blind(events,z):
    out = []
    for date,df in events.groupby("mjd"):
        x = z["axis"][df.index]
        record = dict(mjd=date,n=len(df))
        for k,window in enumerate(("near","blank")):
            u = x[:,k]
            sign = u.real>=0
            smaller = np.zeros(2,dtype=int)
            for _,idx in blocks(df).items():
                n = sign[idx].sum(axis=0)
                smaller += np.minimum(n,len(idx)-n)
            c = np.cos(2*np.angle(u)).mean(axis=0)
            record.update({window+"_agree":int((sign[:,0]==sign[:,1]).sum()),
                           window+"_minor1":smaller[0],window+"_minor2":smaller[1],
                           window+"_cos1":c[0],window+"_cos2":c[1]})
        n = len(df)
        r = record
        ok = (min(r["near_minor1"],r["near_minor2"])>=.20*n
              and r["near_agree"]>=.65*n and r["near_agree"]-r["blank_agree"]>=.1*n
              and min(r["near_cos1"],r["near_cos2"])>=.15)
        out.append(dict(**record,passed=bool(ok)))
    return pd.DataFrame(out)


def report(events,z):
    e = events.reset_index(drop=True).copy()
    p = paired(e,z)
    for k in ("fresh","stale"):
        cross = f.ordinary(z[k])
        e[k] = (cross[:,0].real>0).astype(int)
        e[k+"_blank"] = (cross[:,1].real>0).astype(int)
    a,g = forecast(e)
    t = []
    for date,d in e.groupby("mjd"):
        sent,read,oracle,unguarded,random = z["replay"][d.index].T
        assert np.array_equal(oracle>0,d.fresh.to_numpy()==1)
        t.append(dict(mjd=date,n=len(d),plus=int((sent>0).sum()),blind=int((sent==read).sum()),
                      oracle=int((oracle>0).sum()),pilot=int((unguarded>0).sum()),
                      random_phase=int((random>0).sum())))
    return dict(pairs=p,age=counts(e,p),forecast=a,groups=g,signs=blind(e,z),
                injections=pd.DataFrame(t))
