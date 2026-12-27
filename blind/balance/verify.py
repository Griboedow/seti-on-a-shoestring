"""Offline cross-checks using the published block medians."""
import numpy as np
import pandas as pd
from scipy.constants import c,h,k
from measure import ROOT, score

b = pd.read_csv(ROOT/'blocks.csv')
t = pd.read_csv(ROOT/'test.csv').set_index('field')
ctrl = pd.read_csv(ROOT/'control.csv')
assert len(b) == 35 and len(t) == 27 and not t.passed.any()
assert list(t.index[t.gray]) == ['C40'] and not t.rise.any()
for name, row in t.iterrows():
    x = b[b.field == name].iloc[0]
    for band in ['g','r']:
        loss = 1 - 10**((x[band+'0']-x[band+'2'])/2.5)
        np.testing.assert_allclose(row[band],loss,atol=2e-8)
    for j,w in enumerate([3.4e-6,4.6e-6],1):
        col = f'w{j}'
        np.testing.assert_allclose(row[col],x[col+'_2']-x[col+'_0'],atol=1e-8)
        def density(temp):
            return 2*h*c*c/w**5 / np.expm1(h*c/(k*w*temp))/temp**4
        for temp in (500,800,1200):
            expected = x[f'star{j}']*row.r*(density(temp)/density(x.teff)-1)
            np.testing.assert_allclose(expected,row[f'pred{j}_{temp}'],rtol=2e-7)
a = pd.read_csv(ROOT/'recovery.csv')
assert len(a) == 27*14
replay = score(b)[1]
np.testing.assert_allclose(a.passed,replay.passed,atol=.0002)
for band,d in ctrl.groupby('band'):
    star = d[d.arcsec < 1]
    assert set(star.field) == {826,827} and star.enough.all()
    assert np.ptp(star.delta_mag) < .004
    refs = d[d.used]
    assert len(refs)==10 and refs.arcsec.min()>90
    assert abs(refs.delta_mag.median()) < star.delta_mag.min()/2
print('Predictions, selection, calibration and recovery checks passed.')
