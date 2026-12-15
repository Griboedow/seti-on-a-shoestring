"""Common response definitions on the frozen sparse early-time support."""
import numpy as np
import pandas as pd
from sources import ROOT, PRED, PLANETS, write
from support import SUB,beam

CAT = PLANETS.set_index("kepoi_name")
T = pd.read_csv(ROOT/"early_times.csv")
DATA = pd.read_csv(ROOT/"support.csv.gz")
THETA = np.deg2rad(2.)


def select(k):
    return DATA[DATA.kic==k].sort_values("t").reset_index(drop=True)


def values(k):
    v = T[(T.koi==k)&T.accepted].copy()
    a = CAT.loc[k]
    v["linear"] = a.koi_time0bk+a.koi_period*np.rint((v.expected-a.koi_time0bk)/a.koi_period)
    v["clock_min"] = 1440.*(v.measured-v.linear)
    return v


def clock(t,v):
    if len(v)<4:
        return np.zeros_like(t)
    return np.interp(t,v.measured,v.clock_min)/1440.


class Response:
    def __init__(self,row):
        self.row = row
        x = self.data = select(row.kic)
        self.t = x.t.to_numpy()[:,None]+SUB
        self.denom = x.d@x.w
        self.norm = x.h@x.w
        self.direct = x.d.to_numpy()/self.denom
        self.h = x.h.to_numpy()/self.norm
        self.idx = np.flatnonzero(self.direct>0.)
        new = np.r_[True,np.diff(x.t.values[self.idx])>=.25]
        self.group = np.cumsum(new)-1
        self.starts = np.flatnonzero(new)
        self.epden = np.add.reduceat((self.direct*x.w.to_numpy())[self.idx],self.starts)
        assert np.isclose(self.denom,row.weight2)
        assert len(self.epden)==row.episodes and self.norm>0

    def scores(self,w):
        w = np.asarray(w)
        d = w[...,self.idx]*self.direct[self.idx]
        ep = np.add.reduceat(d,self.starts,axis=-1)/self.epden
        return w@self.direct,w@self.h,ep

    def single(self,w):
        dr,net,ep = self.scores(w)
        return dict(direct=dr,response=net,half_episodes=int((ep>=.5).sum()),
                    missed_episodes=int((ep<=0).sum()))

    def windows(self):
        dates = self.data.t.to_numpy()[self.idx]
        return pd.DataFrame(dict(kic=self.row.kic,source=self.row.source,
             receiver=self.row.receiver,episode=np.arange(len(self.starts))+1,
             quarter=self.data.q.to_numpy()[self.idx[self.starts]],
             first_bkjd=dates[self.starts],last_bkjd=dates[np.r_[self.starts[1:],len(dates)]-1],
             weight2=self.epden*self.denom))
