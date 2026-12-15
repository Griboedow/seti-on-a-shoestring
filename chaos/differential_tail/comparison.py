"""Evaluate absolute decisions and their products on matched, label-free test pairs."""
import numpy as np
import pandas as pd
from evaluate import HERE, DATES, FIRST, save, source, pin
import filters


def run():
    pin()
    rows = pd.read_csv(HERE/"transitions.csv")
    layout = pd.read_csv(HERE/"layout.csv")
    events = []
    transitions = []
    for day in DATES:
        t,x = source(day)
        a = layout[(layout.mjd==day)&~layout.excluded]
        for j in range(20):
            q = a[a.frame//4==j]
            tr = q[q.frame%4!=3]["index"].to_numpy()
            va = q[q.frame%4==3]["index"].to_numpy()
            if len(tr)<16 or len(va)<4:
                continue
            assert np.max(tr)<np.min(va)
            h = filters.matched(x[tr-FIRST].astype(complex))
            u = filters.projections(x[va-FIRST].astype(complex),h)
            z = filters.ordinary(u)
            for i,k in enumerate(va):
                events.append(dict(mjd=day,index=k,group=j,n_train=len(tr),near=z[i,0].real,
                                   blank=z[i,1].real,age=t[k-FIRST+1]-t[tr[-1]-FIRST+1]))
            for i,k in enumerate(va[:-1]):
                r, = rows[(rows.mjd==day)&(rows["first"]==k)].to_dict("records")
                assert r["second"]==va[i+1] and r["frame"]==j*4+3
                p = (z[i].real*z[i+1].real)>0
                transitions.append(dict(mjd=day,group=j,first=k,second=va[i+1],
                    pilot=int(p[0]),pilot_blank=int(p[1]),simple=int(r["near_simple"]>0),
                    joint=int(r["near_joint"]>0),simple_blank=int(r["blank_simple"]>0),
                    joint_blank=int(r["blank_joint"]>0)))
    a,b = pd.DataFrame(events),pd.DataFrame(transitions)
    save("pilot_events",a)
    save("matched",b)
    print(a.assign(near=a.near>0,blank=a.blank>0).groupby("mjd").agg(
        events=("index","size"),single=("near","sum"),blank=("blank","sum")).to_string())
    print(b.assign(pairs=1).groupby("mjd")[["pairs","pilot","simple","joint",
        "pilot_blank","simple_blank","joint_blank"]].sum().to_string())


if __name__=="__main__":
    run()
