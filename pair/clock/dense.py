"""Stress the original grid, retaining its training cut and four-cell score."""
import numpy as np
import pandas as pd
from compare import HERE, data


def fit(x, w, y):
    a = x * np.sqrt(w)[None,:,None]
    at = a.transpose(0,2,1)
    return np.linalg.solve(at@a,at@(np.sqrt(w)*y)[:,None])[:,:,0]


def compute(early, late, freq):
    t = early.time.to_numpy()
    a = 2*np.pi*freq[:,None]*t
    y,w = early.y.to_numpy(),early.w.to_numpy()
    x = np.stack([np.broadcast_to(early.visit.to_numpy()==i,a.shape) for i in [0,1]]+
                 [np.cos(a),np.sin(a)],axis=2)
    b = fit(x,w,y)
    base = fit(x[:,:,:2],w,y)
    rss = lambda m: np.sum(w*(y-m[:,:,0])**2,axis=1)
    power = 1-rss(x@b[:,:,None])/rss(x[:,:,:2]@base[:,:,None])
    peak = np.arctan2(b[:,3],b[:,2])
    result = dict(frequency=freq, explained=power)
    for name in ('raw','corrected'):
        cells = [[],[],[],[]]
        for v,g in late.groupby('visit'):
            theta = 2*np.pi*freq[:,None]*g.time.to_numpy()-peak[:,None]
            x = np.stack([np.ones_like(theta),np.cos(theta),np.sin(theta),
                          np.cos(2*theta),np.sin(2*theta)],axis=2)
            s = g['all'].to_numpy() if name=='corrected' else np.ones(len(g))
            w = g.w.to_numpy()*s*s
            assert np.max(np.linalg.cond(x*np.sqrt(w)[None,:,None]))<10
            b = fit(x,w,g.y.to_numpy()/s)
            assert np.min(b[:,0])>0
            cells[2*(v>=12)+v%2].append(b[:,1]/b[:,0])
        result[name] = np.min([np.mean(block,axis=0) for block in cells],axis=0)
    return pd.DataFrame(result)


def main():
    early, late, f = data()
    span = late.time.max()
    original = pd.read_csv(HERE/'clocks.csv')
    shifts = np.arange(-6400,6401)/64
    fine = np.r_[tuple(sign*2*span/365.25+np.arange(-512,513)/512 for sign in (-1,1))]
    both = np.r_[shifts,fine]
    table = compute(early,late,f+both/span)
    table['cycles'] = both
    center = table.iloc[6400]
    for key in ['raw','corrected']:
        np.testing.assert_allclose(center[key], original[key].iloc[0],atol=1e-10)
    rows = []
    for step in (1,2,4,8,16,32,64,512):
        sample = table.iloc[:12801:64//min(step,64)]
        if step==512:
            sample = pd.concat([sample,table.iloc[12801:]])
        merged = pd.concat([original,sample],ignore_index=True)
        merged = merged.loc[~merged.cycles.round(7).duplicated()]
        keep = merged[(merged.explained>=.70)&(abs(merged.cycles)>=1-1e-8)]
        near = merged[(merged.explained>=.70)&(abs(merged.cycles)<1-1e-8)]
        for key in ('raw','corrected'):
            top = keep.loc[keep[key].idxmax()]
            close = near.loc[near[key].idxmax()]
            rows.append(dict(method=key,step=step,eligible=len(keep),higher=(keep[key]>center[key]).sum(),
                             cycles=top.cycles,period_h=24/top.frequency,explained=top.explained,
                             best=top[key],near_cycles=close.cycles,near=close[key]))
    stats = pd.DataFrame(rows)
    print(stats.round(7).to_string(index=False))
    stats.to_csv(HERE/'resolution.csv',index=False,float_format='%.12g')
    return table,original


if __name__ == '__main__':
    main()
