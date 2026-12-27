"""Offline check of the Gaia comparison, ground statistics and search weights."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from ground import ROOT, SCR, scan, N

k = pd.read_csv(ROOT/'kepler.csv').set_index('kepoi_name')
assert (k.group == 'primary').sum() == 129
g = pd.read_csv(ROOT/'gaia.csv').set_index('source_id')
p = pd.read_csv(ROOT/'pairs.csv')
actual = p[p.shift_arcmin == 0]
assert set(actual.query("pred_pass and group != 'secondary'").koi) == {'K04182.01','K04078.01'}
assert actual.query("group=='secondary' and pred_pass").koi.nunique() == 286
assert not p.query("shift_arcmin>0").pred_pass.any()
for row in p.itertuples():
    a, b = k.loc[row.koi], g.loc[row.source_id]
    sep = SkyCoord(a.ra,a.dec+row.shift_arcmin/60,unit='deg').separation(SkyCoord(b.ra,b.dec,unit='deg'))
    np.testing.assert_allclose(sep.arcsec, row.distance_arcsec, atol=1e-6)
    if abs(row.rel_error) > .0005:
        assert not row.pred_pass and not row.quarter_pass
        continue
    for extra, expected in [(0,row.pred_pass),(.25,row.quarter_pass)]:
        ref = Time(2455197.5+b.reference_time,format='jd',scale='tcb').tdb.jd
        epoch = a.koi_time0bk + 2454833. + a.koi_period*extra
        center = round((ref-epoch)/a.koi_period)
        fp = (epoch+center*a.koi_period-ref)*b.frequency
        trial = [fp]
        if row.ratio == 2:
            trial.append(fp+a.koi_period*b.frequency)
        dif = np.subtract.outer(trial,[b.derived_primary_ecl_phase,b.derived_secondary_ecl_phase])
        assert (np.abs(dif - np.rint(dif)) <= .05).any() == expected

cycles = pd.read_csv(ROOT/'cycles.csv')
t = pd.read_csv(ROOT/'ground.csv').set_index('koi')
assert not t.passed.any() and t.n.sum() == 30708 and t['rank'].count() == 5
for koi, a in cycles.groupby('koi'):
    row = t.loc[koi]
    assert len(a) == row.cycles and (a.loss>0).sum() == row.positive
    np.testing.assert_allclose(a.loss.mean(), row.mean_loss, atol=1e-10)
    assert a.observations.sum() == row.inside
s = pd.read_csv(ROOT/'sensitivity.csv')
assert (s.full <= s.rank_and_sign).all() and (s.rank_and_sign <= s.coverage).all()
assert set(s.koi)==set(k[k.ground].index)==set(t.index)
assert not k.ground.loc['K04182.01']

# Brute-force comparison of phase wraparound, uneven weights and sign.
rng = np.random.default_rng(413)
x = rng.uniform(-5,5,90)
loss = rng.normal(size=len(x))
for width in (.003, .13, .44):
    kernel, n = scan(x,width,13/256)
    scores = kernel @ loss
    for i in [0,1,16,678,990,1999]:
        diff = x-i/N-13/256
        ids = np.round(diff)
        use = abs(diff-ids) <= width/2
        means = [loss[(ids==c)&use].mean() for c in np.unique(ids[use])]
        assert n[i] == len(means)
        np.testing.assert_allclose(scores[i],np.mean(means) if means else 0)
print('Gaia controls, phase comparison, cycle estimates and sparse box tests passed.')
