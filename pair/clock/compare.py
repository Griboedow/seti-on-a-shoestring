"""Relearn every peak from 2010 only, then predict the four later groups."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
LABELS = ['early_even','early_odd','late_even','late_odd']


def data():
    c, = pd.read_csv(PROJECT/'epoch/fits.csv').query(
        "mode=='joint' and band=='rv' and not elliptic").itertuples()
    d = pd.read_csv(PROJECT/'floor/target.csv').sort_values('mjd')
    d['visit'] = (d.mjd.diff()>10).cumsum()
    turns = (d.mjd-(c.epoch-2400000.5))/c.period
    dt = (np.rint(turns-d.phase)+d.phase)*c.period
    assert abs(dt-turns*c.period).max()<.01
    d['time'] = dt-dt.iloc[0]
    early = d[d.visit<2]
    scales = pd.read_csv(PROJECT/'five/remnant/scales.csv')
    late = d[d.visit>=2].merge(scales, on=['visit','scan_id'], validate='one_to_one')
    assert len(early)==27 and len(late)==289 and late.n_all.min()>=10
    return early, late, 1/c.period


def grid(f, span, gap):
    rows = [('orbit',0,f)]
    for label, offsets, scale in [('grid',range(1,101),span), ('unresolved',[.125,.25,.5],span),
                                  ('gap',range(1,6),gap), ('annual',range(1,6),365.25), ('daily',[1],1)]:
        rows.extend((label,sign*x,f+sign*x/scale) for x in offsets for sign in (-1,1))
    for sign,label in [(-1,'scan_minus'),(1,'scan_plus')]:
        rows.extend((label,k,1/.066155+sign*f+k/span) for k in range(-5,6))
    result = pd.DataFrame(rows,columns=['family','offset','frequency'])
    result['cycles'] = (result.frequency-f)*span
    result['period_h'] = 24/result.frequency
    return result


def peaks(early, grid):
    y = early.y.to_numpy()
    w = np.sqrt(early.w.to_numpy())
    base = np.column_stack([early.visit==0,early.visit==1]).astype(float)
    def fit(x):
        a = x*w[:,None]
        b = np.linalg.lstsq(a,y*w,rcond=None)[0]
        return b, np.sum((w*(y-x@b))**2)
    _, flat = fit(base)
    peaks, scores = [], []
    for frequency in grid.frequency:
        x = 2*np.pi*frequency*early.time
        b, error = fit(np.column_stack([base,np.cos(x),np.sin(x)]))
        peaks.append(np.arctan2(b[3],b[2]))
        scores.append(1-error/flat)
    grid['peak_rad'] = peaks
    grid['explained'] = scores
    grid['resolved'] = grid.cycles.abs() >= 1-1e-8
    grid['compatible'] = grid.explained >= .7


def compare(late, grid):
    rng = np.random.default_rng(1817)
    levels = np.array([0.,.005,.01,.02])
    signs = rng.choice([-1,1],(21,256))
    f = grid.frequency.to_numpy()[:,None]
    peaks = grid.peak_rad.to_numpy()[:,None]
    total = np.zeros((len(f),4,2+signs.shape[1]*len(levels)))
    counts = np.zeros(4,dtype=int)
    for v,g in late.groupby('visit'):
        x = 2*np.pi*f*g.time.to_numpy()-peaks
        design = np.stack([np.ones_like(x),np.cos(x),np.sin(x),np.cos(2*x),np.sin(2*x)],axis=2)
        y, w, scale = (g[k].to_numpy() for k in ('y','w','all'))
        group = 2*(v>=12)+v%2
        counts[group] += 1
        mean = np.average(y,weights=w)
        draws = mean+(y-mean)[:,None]*signs[v-2]
        plus = np.concatenate([draws+mean*a*np.cos(x[0,:,None]) for a in levels],axis=1)
        for tag, factor in [('raw',np.ones_like(scale)), ('corrected',scale)]:
            weights = np.sqrt(w)*factor
            a = design*weights[None,:,None]
            rhs = (np.column_stack([y,plus]) if tag=='raw' else y[:,None])/factor[:,None]
            b = np.linalg.pinv(a)[:,:2,:] @ (rhs*weights[:,None])
            val = b[:,1]/b[:,0]
            val[(np.linalg.cond(a)>10),:] = np.nan
            val[b[:,0]<=0] = np.nan
            if tag=='raw':
                total[:,group,0] += val[:,0]
                total[:,group,2:] += val[:,1:]
            else:
                total[:,group,1] += val[:,0]
    assert counts.tolist()==[5,5,6,5]
    total /= counts[None,:,None]
    low = total.min(axis=1)
    for i, method in enumerate(['raw','corrected']):
        grid[method] = low[:,i]
        for j,label in enumerate(LABELS):
            grid[method+'_'+label] = total[:,j,i]
    assert np.isfinite(low).all() and grid.compatible.iloc[0]
    comp = grid.resolved.to_numpy()
    eligible = comp & grid.compatible.to_numpy()
    sims = low[:,2:].reshape(len(f),len(levels),-1)
    output = []
    for j,level in enumerate(levels):
        scores = sims[:,j,:]
        target = scores[0]
        positive = target > 0
        all_win = target > scores[comp].max(axis=0)
        early_win = target > scores[eligible].max(axis=0)
        output.append(dict(level=level, trials=len(target), positive=positive.sum(),
                           wins=all_win.sum(), compatible_wins=early_win.sum(),
                           positive_wins=(positive & early_win).sum()))
    return pd.DataFrame(output)


def main():
    early, late, f = data()
    span = late.time.max()
    gap = early.groupby('visit').time.mean().diff().iloc[1]
    trials = grid(f,span,gap)
    peaks(early,trials)
    recovery = compare(late,trials)
    print('span, gap, frequency',span,gap,f)
    print(trials.iloc[0])
    for method in ['raw','corrected']:
        print(method)
        for family,a in trials.iloc[1:].groupby('family'):
            print(family,len(a),a.compatible.sum(),(a[method]>=trials[method].iloc[0]).sum(),
                  a[method].max(),a.loc[a.compatible,method].max())
        print(trials[trials.compatible & trials.resolved].nlargest(4,method).iloc[:,:9])
    print(recovery)
    for file, d in [('clocks',trials),('recovery',recovery)]:
        d.to_csv(HERE/(file+'.csv'),index=False,float_format='%.13g')


if __name__ == '__main__':
    main()
