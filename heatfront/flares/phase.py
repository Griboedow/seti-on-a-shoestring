"""One-sided conditional randomization of the fixed infrared phase."""
import sys

import numpy as np
import pandas as pd

from extract import CACHE, PROJECT

N = 100000


def clocks(median):
    root = PROJECT/"epoch"
    joint = pd.read_csv(root/"fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    q = pd.read_csv(root/"rv.csv.gz").query("converged and enough_scans")
    phase = (median-q.epoch)/q.period - q.combined_W2
    return {"main":joint,"early":q.loc[phase.idxmax()],"late":q.loc[phase.idxmin()]}


def phase(time,clock):
    return ((time-clock.epoch)/clock.period-clock.combined_W2+.5)%1-.5


def simulate(rng,t,cos,n,injected):
    p = (1+cos) if injected else np.ones_like(cos)
    p = p / p.sum()
    out = np.empty(N)
    left = 0
    while left < N:
        ids = rng.choice(len(t),p=p,size=(N-left,n))
        if n>1:
            selected = np.sort(t[ids],axis=1)
            ids = ids[np.all(np.diff(selected,axis=1)*86400>=1800,axis=1)]
        out[left:left+len(ids)] = cos[ids].sum(axis=1)
        left += len(ids)
    return out


def evaluate(data,key,clock,scenario):
    rng = np.random.default_rng(413811)
    counts,excess,nulls,injected,shifted = [],[],[],[],[]
    for sector,df in data.groupby("sector"):
        n = df[key].sum()
        real,reference = 0.,0.
        null,power,shift = np.zeros((3,N))
        for _,block in df.groupby("block"):
            events = block[block[key]]
            if not len(events):
                continue
            t = block[block.r2].time.to_numpy()
            c = np.cos(2*np.pi*phase(t,clock))
            real += np.cos(2*np.pi*phase(events.time.to_numpy(),clock)).sum()
            reference += len(events)*c.mean()
            null += simulate(rng,t,c,len(events),False)
            power += simulate(rng,t,c,len(events),True)
            # Shift all starts in the same block by a shared offset in exposure rank.
            idx = np.searchsorted(t,events.time.to_numpy())
            ids = (idx[None,:]+rng.integers(len(t),size=(N,1))) % len(t)
            shift += c[ids].sum(axis=1)
        counts.append(n)
        excess.append(real-reference)
        nulls.append(null-reference)
        injected.append(power-reference)
        shifted.append(shift-reference)
    total = sum(counts)
    if not total:
        return dict(case=scenario,n=0)
    score = sum(excess)
    tail = lambda samples: (1+np.sum(sum(samples)>=score-1e-10))/(N+1)
    alpha = .05 if 20 in data.sector.values else .01
    cutoff = np.quantile(sum(nulls),1-alpha,method="higher")
    hit = (sum(injected)>cutoff) & np.all(np.array(injected)>0,axis=0)
    row = dict(case=scenario,n=total,adjusted=score/total,p=tail(nulls),block_p=tail(shifted),
               alpha=alpha,cutoff=cutoff/total,strong_hits=int(hit.sum()),trials=N)
    for sector,count,delta in zip(sorted(data.sector.unique()),counts,excess):
        row[f"s{sector}"] = delta/count if count else np.nan
    return row


def main(later):
    sectors = pd.read_csv("later_cuts.csv").sector.tolist() if later else [19,60]
    data = pd.concat([pd.read_csv(CACHE/f"s{s}.csv") for s in sectors],ignore_index=True)
    reference = clocks(data.time.median())
    rows = [evaluate(data,"main",clock,k) for k,clock in reference.items()]
    rows.append(evaluate(data,"strict",reference["main"],"strict"))
    out = pd.DataFrame(rows)
    print(out.to_string(index=False))
    events = data[data.main|data.strict|data.neg].drop(columns=["r1","r5"]).copy()
    events["phase"] = phase(events.time,reference["main"])
    print(events[["sector","main","phase","lower_rise","background"]].to_string(index=False))
    prefix = "later_" if later else ""
    out.to_csv(prefix+"scores.csv",index=False,float_format="%.8g")
    events.to_csv(prefix+"events.csv",index=False,float_format="%.15g")


if __name__=="__main__":
    main("--followup" in sys.argv)
