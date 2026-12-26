"""Use optical information to predict the IR depths and r alone to predict g."""
import numpy as np
import pandas as pd

from archive import FMT, ROOT, checked
from envelope import bounds, depth, loss

BANDS = [('Kepler', 'Spit36', ('quad', 'four')), ('Kepler', 'Spit45', ('quad',)),
         ('B', 'uniform', ('quad',))]


def kic():
    x = np.array([.18, .22, .26])
    out = []
    for optical, ir, laws in BANDS:
        lo, hi, n = bounds('KIC', optical, ir, loss(x), laws=laws)
        for k, dm in enumerate(x):
            row = dict(optical=optical, infrared=ir, models=n, delta=dm, min_depth=depth(lo[k]),
                       max_depth=depth(hi[k]))
            for test in (.07, .10):
                row[f'dilution_if_{test:.2f}'] = max(0., 1.-loss(test)/lo[k])
            out.append(row)
    data = pd.DataFrame(out)
    print(data.round(5).to_string(index=False))
    data.to_csv(ROOT/'kic.csv', index=False, float_format=FMT)


def photometry():
    return pd.read_csv(checked('photometry.csv'))


def baseline(data, suffix):
    return np.nanmedian(data.loc[data.band == 'ps1_'+suffix, 'mag'])


def ztf(data, suffix):
    return data[(data.band == 'z'+suffix) & np.isfinite(data.mag)].sort_values('mjd').copy()


def window(t):
    return np.floor((t-58000)/30.).astype(int)


def grouped(data, suffix):
    points = ztf(data, suffix)
    return points.groupby(window(points.mjd)).agg(median=('mag', 'median'), n=('mag', 'size'),
                                                  date=('mjd', 'median'))


def red_anchor(data):
    red = ztf(data, 'r')
    return red[red.year.between(2018., 2019., inclusive='left')].mag.median()


def maximum(reference, anchor, base, margin=0., shift=0.):
    # To favor a gray mask choose the brighter reference baseline, a fainter
    # recovery level, and the shallower deep anchor. A positive magnitude is faint.
    now = loss(reference+margin-(base-shift))
    floor = loss(anchor-margin-(base-shift))
    return np.clip(now/floor, 0., 1.)


def predict(data, red):
    anchor = red_anchor(data)
    base = baseline(data, 'r')
    max_r = maximum(red, anchor, base)
    high_r = maximum(red, anchor, base, .05, .10)
    x = np.stack([max_r, high_r])
    _, y, n = bounds('J1812', 'Sloanr', 'Sloang', x)
    return dict(models=n, r_anchor=anchor, r_base=base, r_depth=red-base, max_r=max_r,
                stress_r=high_r, max_g_depth=depth(y[0]), stress_g_depth=depth(y[1]))


def j1812():
    data = photometry()
    ref = grouped(data, 'r')
    n_g = data.loc[data.band == 'zg', 'mjd'].map(window).value_counts()
    paired = ref[(ref.n >= 2) & ref.index.isin(n_g[n_g >= 2].index)]
    table = pd.DataFrame(predict(data, paired['median'].values), index=paired.index)
    table['date'] = paired.date
    table['nr'] = paired.n
    table['ng'] = n_g.loc[paired.index]
    table['test'] = table.r_depth.between(.2, 2.5)
    print('J1812', len(paired), 'paired windows,', table.test.sum(), 'in forecast')
    print(table.iloc[0].to_string())
    table.to_csv(ROOT/'forecast.csv', index_label='window', float_format=FMT)


if __name__ == '__main__':
    kic()
    j1812()
