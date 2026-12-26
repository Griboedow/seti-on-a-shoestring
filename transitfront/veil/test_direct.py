"""Small independent checks on the two direct archive reductions."""
import numpy as np
import pandas as pd

from archive import ROOT
from centroid import assess, estimates, scores
from continuous import verify
from envelope import loss
from forecast import BANDS
from reduce import summarize
import raw


def check_positions():
    rng = np.random.default_rng(8142)
    vectors = []
    step = np.array([43., -17.])
    for start, n in [(56850., 11), (57025., 10)]:
        t = start + 365.25*np.arange(n)
        event = ((t >= 58300.) & (t <= 59250.)).astype(float)
        design = np.column_stack([np.ones(n), t-t.mean(), event])
        slope = rng.standard_normal((13, 2))*.01
        sky = rng.standard_normal((n, 1, 2))*13.
        x = sky + (t-t.mean())[:, None, None]*slope + rng.standard_normal((13, 2))*45.
        x[:, 0] += event[:, None]*step
        fitted = estimates(t, x, correct=False)[0]
        brute = np.linalg.lstsq(design, x.reshape(n, -1), rcond=None)[0][-1].reshape(13, 2)
        np.testing.assert_allclose(fitted, brute, atol=1e-8)
        vectors.append((t, x))
    x, y, score, ranks, passed = assess(vectors)
    for result in (x, y):
        np.testing.assert_allclose(result[0], step, atol=1e-8)
        np.testing.assert_allclose(result[1:], 0., atol=1e-8)
    np.testing.assert_allclose(score[0], np.linalg.norm(step))
    assert passed and np.isclose(ranks[0], 1./110)
    a = rng.normal(size=(11, 1, 2))
    b = rng.normal(size=(10, 1, 2))
    check = np.zeros((11, 10))
    for i, u in enumerate(a[:, 0]):
        for j, v in enumerate(b[:, 0]):
            lu, lv = np.linalg.norm(u), np.linalg.norm(v)
            check[i, j] = min(lu, lv)*(u @ v)/(lu*lv)
    np.testing.assert_allclose(scores(a, b)[:, :, 0], check)


def check_magnitudes():
    raw.use(raw.SECOND)
    # A halo contaminates the first band only. A two-point visit must be dropped.
    frame = pd.DataFrame(dict(mjd=[58000,58001,58002,58100,58101,58700,58701,58702,58703],
                              w1mpro=[11.,11.,11.,11.,11.,11.1,11.2,11.3,18.],
                              w2mpro=[11.,11.,11.,11.,11.,11.1,11.2,11.3,18.],
                              w1sigmpro=.01, w2sigmpro=.01, w1rchi2=1., w2rchi2=1.,
                              cc_flags=['00']*8+['h0'], moon_masked='00', sso_flg=0, qual_frame=1))
    np.testing.assert_allclose(summarize(frame, 1).depth, [0., .2])
    np.testing.assert_allclose(summarize(frame, 1, halo=True).depth, [0., .25])
    np.testing.assert_allclose(summarize(frame, 2).depth, [0., .25])


def check_tables():
    d = pd.read_csv(ROOT/'depths.csv').query('not halo')
    visits = pd.read_csv(ROOT/'visits.csv').query('not halo')
    for key in ('direct', 'giant'):
        g = pd.read_csv(ROOT/f'{key}_gaia.csv')
        for s in d[d.star == key].itertuples():
            v = visits[(visits.star == key) & (visits.band == s.band) & (visits.mjd == s.mjd)]
            assert len(v) == 1
            base = v.depth.iat[0]
            if s.origin == 'corrected':
                base -= v.zero.iat[0]
            np.testing.assert_allclose(base, s.y, atol=1.e-9)
            near = g[abs(g.mjd-s.mjd) <= 91.3]
            assert len(near) == s.ng and np.isclose(near.g.median(), s.g)
            mins = near[f'min_w{s.band}'].sort_values().to_numpy()
            # Median G is between the two middle observed values, as is its bound.
            assert mins[(s.ng-1)//2]-1e-8 <= s.forecast <= mins[s.ng//2]+1e-8


def check_continuous():
    # Bound discretization error at every matched visit and every stress input.
    g = pd.read_csv(ROOT/'depths.csv').g.unique()
    rp = pd.read_csv(ROOT/'bp.csv').rp.to_numpy()
    rows = [verify('KIC', a, b, loss(np.r_[g, g-.02]), laws, True) for a, b, laws in BANDS[:2]]
    rows.append(verify('KIC', 'I', 'B', loss(np.r_[rp, rp+.02]), ('quad',), False))
    for row in rows:
        print(row['band_a'], row['band_b'], row['samples'], row['mag_gap_4096'])
        assert row['mag_gap_4096'] < 1.e-6


if __name__ == '__main__':
    check_positions()
    check_magnitudes()
    check_tables()
    check_continuous()
    print('Direct archive checks passed.')
