"""Recount the second checkpoint without access to the raw archive."""
import pandas as pd
import numpy as np

from acquire import ROOT
from decisions import predict


def check():
    a,b = [pd.read_csv(ROOT/f'{stage}_events.csv') for stage in ['checkpoint','second']]
    s = predict(pd.concat([a,b],ignore_index=True)).to_csv(index=False,float_format='%.13g')
    assert s==(ROOT/'second_forecast.csv').read_text()
    events = b[b.kepid==7849854].sort_values('time')
    period = pd.read_csv(ROOT/'hosts.csv').query('kepid==7849854').koi_period.item()
    lag = abs(np.diff(events.time).item()-26*period)*1440.
    pair = pd.read_csv(ROOT/'pairs.csv')
    np.testing.assert_allclose(lag,pair.threshold_minutes,rtol=1.e-7)
    np.testing.assert_array_equal(pair.pairs,np.where(pair.q1==pair.q2,pair.n1*(pair.n1-1)//2,pair.n1*pair.n2))
    np.testing.assert_allclose(pair.rate,pair.close/pair.pairs)
    np.testing.assert_allclose(pair.rate_window,pair.within/pair.pairs)
    samples = pd.read_csv(ROOT/'donors.csv')
    placements = pd.read_csv(ROOT/'placements.csv')
    mimics = pd.read_csv(ROOT/'mimics.csv')
    assert (placements.trials==samples.patches.sum()).all()
    assert (placements.passes>=placements.stronger).all()
    assert (mimics.kepid!=7849854).all()
    assert not mimics.duplicated(['method','kepid','quarter','cadence']).any()
    assert np.array_equal(mimics.weak>=events.weak.max(),mimics.stronger)
    for r in pd.read_csv(ROOT/'star_trials.csv').itertuples():
        assert r.clean>=r.selected>=max(r.core_larger,r.extra_larger,r.total_larger)
    print('Verified forecasts, 26-orbit separation, pair counts, translated records and stellar trials.')


if __name__=='__main__':
    check()
