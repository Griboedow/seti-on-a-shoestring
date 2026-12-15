"""Recompute the image decomposition, timing comparisons and campaign totals offline."""
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
def read(name):return pd.read_csv(ROOT/(name+'.csv'))
def equal(x,y,atol=.0001):
    np.testing.assert_allclose(x,y,atol=atol,rtol=1.e-7)

frames=read('pixel_checks')
assert frames.good.sum()==55484 and frames.n_transits.sum()==106 and frames.relative_sap_error.max()<1.4e-7
s=read('cadence_check')
assert s.n.sum()==4949 and s.correlation.min()>.9997
d=read('events')
r=read('trend_checks')
t=read('minute_samples')
p=read('images')
assert len(d)==len(r)==42
equal(d.star_ppm,r.median_star_ppm)
equal(d.aperture_ppm,d.star_ppm+d.motion_ppm+d.sky_ppm+d.residual_ppm)
for row in d.itertuples():
    a=p[(p.split==row.split)&(p.episode==row.episode)&(p.component==row.component)]
    ap=a[a.aperture]
    equal(ap.measured.sum()/ap['median'].sum()*1.e6,row.aperture_ppm)
    equal(ap.star.sum()/ap['median'].sum()*1.e6,row.star_ppm)
for row in read('boundaries').itertuples():
    data=t[t.quarter==row.quarter]
    dt=(data.bkjd-row.start)/(row.end-row.start)
    x,y,z=[data.ppm[(dt>=j)&(dt<j+1)].mean() for j in [-1,0,1]]
    equal([x,y,z,y-x,y-z,y-.5*(x+z)],[row.before,row.inside,row.after,row.rise,row.fall,row.excess])
    assert abs(row.change_500-500.)<.001 and abs(row.change_1500-1500.)<.001
for key,expected in [('direct',[328.12,114.98,208.47]),('contrast',[646.40,20.87,519.93])]:
    g=d[(d.component==key)&(d.split=='late')]
    h=r.loc[g.index]
    a=np.average(h[['median_star_ppm','line_star_ppm','slope_prediction_star_ppm']],axis=0,
                 weights=g.weight/g.relative_noise_ppm)
    equal(a,expected,atol=.006)
print('Verified 42 image fits, 2 boundary tests and 2 later pooled comparisons.')
