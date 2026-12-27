"""Recompute the saved clock comparison independently using normal equations."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
LABELS = ['early_even','early_odd','late_even','late_odd']


def coefficients(design, w, y):
    right = (design.transpose(0,2,1)*w[:,None,:])
    return np.linalg.solve(right @ design, right @ y[:,:,None])[:,:,0]


def verify():
    c = pd.read_csv(HERE/'clocks.csv')
    assert c.frequency.is_unique and len(c)==251
    d = pd.read_csv(PROJECT/'floor/target.csv').sort_values('mjd')
    d['visit'] = d.mjd.diff().gt(10).cumsum()
    d = d.merge(pd.read_csv(PROJECT/'five/remnant/scales.csv'),on=['visit','scan_id'],how='left')
    clock, = pd.read_csv(PROJECT/'epoch/fits.csv').query(
        "mode=='joint' and band=='rv' and not elliptic").itertuples()
    assert abs(c.frequency.iloc[0]-1/clock.period)<1e-12
    turns = np.floor((d.mjd+2400000.5-clock.epoch)/clock.period-d.phase+.5)+d.phase
    t = (turns-turns.iloc[0]).to_numpy()*clock.period
    phase = (c.frequency.to_numpy()[:,None]*t[None,:] % 1)*2*np.pi
    early = d.visit.to_numpy()<2
    m = np.stack([np.broadcast_to(d.visit.to_numpy()[early]==i,phase[:,early].shape)
                  for i in [0,1]]+[np.cos(phase[:,early]),np.sin(phase[:,early])],axis=2)
    w,y = (d.loc[early,k].to_numpy() for k in ('w','y'))
    b = coefficients(m,w[None,:],y[None,:])
    peak = np.arctan2(b[:,3],b[:,2])
    np.testing.assert_allclose(peak,c.peak_rad,atol=1e-8)
    base = coefficients(m[:,:,:2],w[None,:],y[None,:])
    ss = lambda x: (w*(x-y)**2).sum(axis=1)
    r2 = 1-ss((m @ b[:,:,None])[:,:,0])/ss((m[:,:,:2] @ base[:,:,None])[:,:,0])
    np.testing.assert_allclose(r2,c.explained,atol=1e-8)
    compatible = (r2>=.70) & c.resolved.to_numpy()
    assert compatible.sum()==80 and c.resolved.sum()==244
    for method in ('raw','corrected'):
        cells = [[] for _ in LABELS]
        for v,g in d[~early].groupby('visit'):
            x = phase[:,g.index]
            design = np.stack([np.ones_like(x),np.cos(x),np.sin(x),np.cos(2*x),np.sin(2*x)],axis=2)
            scale = g['all'].to_numpy() if method=='corrected' else np.ones(len(g))
            fit = coefficients(design,(g.w.to_numpy()*scale**2)[None,:],(g.y.to_numpy()/scale)[None,:])
            z = (fit[:,1]+1j*fit[:,2])*np.exp(-1j*peak)/fit[:,0]
            cells[2*(v>=12)+v%2].append(z.real)
        means = np.array([np.mean(group,axis=0) for group in cells]).T
        np.testing.assert_allclose(means,c[[method+'_'+k for k in LABELS]],atol=3e-9)
        low = means.min(axis=1)
        np.testing.assert_allclose(low,c[method],atol=3e-9)
        assert np.argmax(low)==0
        runner = c.loc[c[method].iloc[1:].idxmax()]
        assert (runner.family,runner.offset)==('annual',-2)
        print(method, 'minimum and runner-up (%)', 100*low[0],100*low[1:].max())
    recovery = pd.read_csv(HERE/'recovery.csv')
    assert recovery.positive_wins.tolist()==[1,19,66,156]


if __name__ == '__main__':
    verify()
