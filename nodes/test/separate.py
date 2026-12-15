"""Check Kepler-27 shoulders with disjoint windows for estimating the local slope."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from shoulders import KIC,PRIMARY,exposure_map
from orbit import HERE,SPLITS,load,survey,write


def corr(x,y):
    # Supports draws stacked along axis 0.
    a,b = [rankdata(t,axis=-1) for t in (x,y)]
    a -= a.mean(axis=-1,keepdims=True)
    b -= b.mean(axis=-1,keepdims=True)
    return (a*b).sum(axis=-1)/np.sqrt((a*a).sum(axis=-1)*(b*b).sum(axis=-1))


def boot(d,field):
    # Resample whole transit cycles, retaining both sides when available.
    rng = np.random.default_rng([5792202,4096])
    units = d.cycle.unique()
    selected = rng.choice(units,(4096,len(units)))
    ind = {u:np.flatnonzero(d.cycle.to_numpy()==u) for u in units}
    positions = [np.concatenate([ind[i] for i in row]) for row in selected]
    # Group draws by their number of points to keep the calculation vectorized.
    length = np.array([len(row) for row in positions])
    x,y = d.pred.to_numpy(),d[field].to_numpy()
    pools = []
    for n in np.unique(length):
        ii = np.stack([positions[i] for i in np.flatnonzero(length==n)])
        pools.append(corr(x[ii],y[ii]))
    return corr(x,y),*np.quantile(np.concatenate(pools),[.025,.975])


def main():
    data = pd.read_csv(HERE/"k27_shoulders.csv")
    data = data[~data.cycle.isin(data.loc[data.in_contrast,"cycle"])]
    qmap = {q.number:q for split in SPLITS for q in load(KIC,split)}
    results = []
    for low,high in [(1.05,1.35),(1.05,1.55),(1.20,1.50)]:
        rows = []
        assert low>.51+24*survey.CADENCE+.01
        for g in data.itertuples():
            q = qmap[g.quarter]
            dt = q.t-g.center_bkjd
            used = (exposure_map(q)>0).any(axis=0)
            _,scale = survey.residual(q)
            y = q.fields[PRIMARY]
            before,after = [(dt*sign>=low)&(dt*sign<high)&q.good&(~used) for sign in (-1,1)]
            if min(before.sum(),after.sum())<6:
                continue
            dy = np.median(y[after])-np.median(y[before])
            time = np.median(q.t[after])-np.median(q.t[before])
            pred = dy/time/scale*g.mask_offset_hour/24
            rows.append(dict(cycle=g.cycle,pred=pred,median_residual=g.median_residual,
                             line_residual=g.line_residual))
        d = pd.DataFrame(rows)
        for field in ("median_residual","line_residual"):
            rho,left,right = boot(d,field)
            results.append(dict(slope_start_days=low,slope_end_days=high,field=field,intervals=len(d),
                                transits=d.cycle.nunique(),spearman=rho,boot025=left,boot975=right))
    write(pd.DataFrame(results),"k27_separate.csv")
    print(pd.DataFrame(results).round(3).to_string(index=False))


if __name__=="__main__":
    main()
