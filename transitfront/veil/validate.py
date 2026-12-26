"""Test the predicted g bounds and examine one-day pairs and a second color."""
import numpy as np
import pandas as pd

from archive import FMT, ROOT
from envelope import depth, bounds
from forecast import baseline, photometry, grouped, maximum, predict, ztf


def gaps(data, table):
    out = table.copy()
    out['year'] = np.floor(2000.+(out.date-51544.)/365.25).astype(int)
    out['excess'] = out.g_depth-out.max_g_depth
    out['stress_gap'] = out.g_depth-.15-out.stress_g_depth
    # Analytic envelopes for a uniform red disk and blue intensity mu or mu^2.
    for index in (1, 2):
        out[f'mu{index}_gap'] = out.g_depth-depth(1-(1.-out.max_r)**(1+index/2))
    return out


def evaluate(data):
    prediction = pd.read_csv(ROOT/'forecast.csv', index_col='window')
    blue = grouped(data, 'g').loc[prediction.index]
    assert np.all(blue.n == prediction.ng)
    prediction['g_depth'] = blue['median']-baseline(data, 'g')
    prediction['lag_days'] = blue.date-prediction.date
    return gaps(data, prediction)


def oneday(data):
    # Greedy minimum-separation matching without reuse, after within-day medians.
    nights = []
    for name in ('g', 'r'):
        d = ztf(data, name)
        nights.append(d.groupby(np.floor(d.mjd))[['mjd', 'mag']].median())
    g, r = nights
    lag = g.mjd.values[:, None]-r.mjd.values[None, :]
    i, j = np.nonzero(abs(lag) <= 1.)
    used_g, used_r, pairs = set(), set(), []
    for ix in np.argsort(abs(lag[i, j])):
        a, b = i[ix], j[ix]
        if a in used_g or b in used_r:
            continue
        used_g.add(a)
        used_r.add(b)
        pairs.append(dict(date=r.mjd.iloc[b], r=r.mag.iloc[b], g=g.mag.iloc[a],
                          lag_days=lag[a, b]))
    table = pd.DataFrame(pairs).sort_values('date').reset_index(drop=True)
    for k, v in predict(data, table.r.values).items():
        table[k] = v
    table['g_depth'] = table.g-baseline(data, 'g')
    table['test'] = table.r_depth.between(.2, 2.5)
    return gaps(data, table)


def other(data):
    red, infra = grouped(data, 'r'), grouped(data, 'i')
    ids = infra.index[infra.n >= 2].intersection(red.index[red.n >= 2])
    paired = infra.loc[ids]
    values = ztf(data, 'i')
    anchor = values[values.year.between(2020., 2021., inclusive='left')].mag.median()
    x = maximum(paired['median'].values, anchor, baseline(data, 'i'))
    _, hi, n = bounds('J1812', 'Sloani', 'Sloanr', x, ('quad',))
    table = pd.DataFrame(dict(window=ids, nmodels=n, date=paired.date, max_i=x,
                              i_depth=paired['median']-baseline(data, 'i'),
                              r_depth=red.loc[ids, 'median']-baseline(data, 'r'),
                              max_r_depth=np.where(hi >= 1.-1.e-12, np.nan, depth(hi))))
    table['excess'] = table.r_depth-table.max_r_depth
    table['test'] = table.i_depth.between(.2, 2.5)
    return table


def main():
    data = photometry()
    print('PS1 baselines', {a: baseline(data, a) for a in ('g', 'r', 'i')})
    for key, result in [('test', evaluate(data).reset_index()), ('pairs', oneday(data)),
                        ('i_check', other(data))]:
        use = result[result.test]
        print(key, len(result), 'eligible', len(use))
        if key == 'i_check':
            print(result.round(4).to_string(index=False))
        else:
            for field in ('excess', 'stress_gap', 'mu1_gap', 'mu2_gap'):
                x = use[field]
                print(field, 'positive', (x > 0).sum(), 'median', x.median(), 'max', x.max(),
                      'years', sorted(set(use.year[x > 0])))
            if key == 'test':
                print(use[['date', 'lag_days', 'r_depth', 'g_depth', 'max_g_depth', 'excess',
                           'stress_gap']].round(4).to_string(index=False))
        result.to_csv(ROOT/f'{key}.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
