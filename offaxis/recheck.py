"""Audit all later alignments and measured pixel residuals from saved tables."""
import numpy as np
import pandas as pd
from camera import ROOT
from joint import targets


def verify():
    fits = pd.read_csv(ROOT/'prf_fit.csv')
    trials = pd.read_csv(ROOT/'prf_trials.csv.gz')
    px = pd.read_csv(ROOT/'prf_pixels.csv')
    for stage in ['return','extra']:
        images = pd.read_csv(ROOT/f'{stage}_images.csv')
        cover = pd.read_csv(ROOT/f'{stage}_coverage.csv')
        test = pd.read_csv(ROOT/f'{stage}_summary.csv')
        for r in targets().itertuples():
            e = images[images.kepid==r.kepid]
            n = cover[cover.kepid==r.kepid]
            a = test[test.kepid==r.kepid].iloc[0]
            m = (np.hypot(e.east-r.east,e.north-r.north)<=1.6)&(e.amplitude/r.amplitude).between(1/1.4,1.4)
            assert np.array_equal(e.match,m)
            assert n.matches.sum()==m.sum() and len(e)==n.hits.sum()
            assert e[m].roll.nunique()==a.matching_rolls
            assert a.recovered<=min(a[f'found{i}'] for i in range(4))
            assert a.missed_all<=a.trials-max(a[f'found{i}'] for i in range(4))
    for r in fits.itertuples():
        p = px[(px.kepid==r.kepid)&(px.model==r.model)]
        a = p[(p.optimal==0)&(p.quarter<10)]
        b = p[(p.optimal==1)&(p.quarter<10)]
        c = p[p.quarter==15]
        np.testing.assert_allclose((p.actual-p.predicted)/p.scale,p.residual,atol=2e-7)
        expected = np.linalg.norm(b.predicted/b.scale)
        measured = (b.predicted*b.actual/b.scale**2).sum()/expected
        np.testing.assert_allclose([r.expected,r.measured,r.loss,r.worst],
                                   [expected,measured,(a.residual**2).sum(),abs(a.residual).max()])
        if len(c):
            np.testing.assert_allclose([r.fifth,r.max_fifth],[(c.residual**2).sum(),abs(c.residual).max()])
        if r.model=='native':
            d = trials[trials.kepid==r.kepid]
            assert len(d)==2048
            for key in ['loss','discrepancy']+(['fifth'] if len(c) else []):
                print(r.kepid,key,int((abs(d[key])>=abs(getattr(r,key))).sum()),'of',len(d))
    print('Checked all aligned positions, amplitudes, withheld pixels and fifth image.')


if __name__=='__main__':
    verify()
