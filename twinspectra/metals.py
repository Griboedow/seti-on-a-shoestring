"""Fit differential neutral-line contrasts in the Hawkins et al. wide binaries."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parent
BASE = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/492/1164/'
SOURCES = [
    ('tablea1&-out.max=unlimited&-out=Name,El,lambda,EP,logeps',
     'f4d5f4a18af23d8457d3c86c93c017be47f4a3b1e1fe87e5511ce9c9cb1da90d'),
    ('table3&-out.max=unlimited',
     '86c03e65f4ab101f46e69cbff1c6c7b78ac9857e55f0b1235a9f4531d0df26d7'),
]
ENERGY = dict(Fe=7.9024, Si=8.15168, Ni=7.6398, Cr=6.76651, Co=7.88101, Mn=7.43402)
RATIOS = ['FeSi', 'NiCr', 'CoMn']


def load(i):
    url, digest = SOURCES[i]
    path = ROOT / 'scratch' / f'line{i}'
    if path.exists():
        content = path.read_bytes()
    else:
        response = requests.get(BASE + url, timeout=90)
        response.raise_for_status()
        content = response.content
    lines = [s for s in content.splitlines() if s and not s.startswith(b'#')]
    if hashlib.sha256(b'\n'.join(sorted(lines))).hexdigest() != digest:
        raise ValueError(f'Check catalog version or connection for {BASE + url}')
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(content)
    return pd.DataFrame([s.decode().split('\t') for s in lines[3:]],
                        columns=lines[0].decode().split('\t'))


def match(a, b):
    distance = np.abs(a[:, None] - b)
    # The penalty for one bad match exceeds every admissible cost combined.
    cost = np.where(distance <= .6, distance, 1 + min(distance.shape))
    i, j = linear_sum_assignment(cost)
    use = distance[i, j] <= .6
    return i[use], j[use]


def matched(validation):
    df = load(0)
    df['species'] = df.El.str.strip()
    df['star'] = df.Name.str[-1]
    df['binary'] = df.Name.str[:-1]
    assert set(df.star) == {'A', 'B'} and df.binary.nunique() == 25
    df['EP'] = df.EP.astype(float)
    df['lambda'] = df['lambda'].astype(float)
    for name, g in df.groupby('binary'):
        for ratio in RATIOS:
            use = validation or ratio == 'FeSi'
            lines = []
            for element in [ratio[:2], ratio[2:]]:
                group = g[g.species == element + ' I'].copy()
                if use:
                    group['value'] = group.logeps.astype(float)
                    assert np.isfinite(group.value).all()
                else:
                    group['value'] = 0.
                pair = group.pivot_table(index=['lambda', 'EP'], columns='star',
                                         values='value', aggfunc='median')
                pair = pair.reindex(columns=['A', 'B']).dropna().reset_index()
                lines.append((pair.A.to_numpy()-pair.B.to_numpy(),
                              ENERGY[element] - pair.EP.to_numpy(),
                              pair['lambda'].to_numpy()))
            (a, ea, wa), (b, eb, wb) = lines
            i, j = match(ea, eb)
            yield name, ratio, a, b, i, j, wa, wb, ea, eb, use


def measure(values):
    if not len(values):
        return np.nan, np.nan, np.nan, np.nan
    mid = np.median(values)
    scatter = max(.02, 1.253*1.4826*np.median(abs(values-mid))/np.sqrt(len(values)))
    # Extremes over all one-match omissions.
    lower, upper = sorted([np.median(np.sort(values)[1:]), np.median(np.sort(values)[:-1])]) \
        if len(values) > 1 else [np.nan, np.nan]
    return mid, scatter, lower, upper


def analyze(validation):
    results, lines = [], []
    for name, ratio, a, b, i, j, wa, wb, ea, eb, use in matched(validation):
        row = dict(binary=name, ratio=ratio, count=len(i))
        if use:
            v = a[i] - b[j]
            m, s, lo, hi = measure(v)
            row.update(offset=m, scatter=s, omit_min=lo, omit_max=hi,
                       unmatched=np.median(a)-np.median(b) if len(a) and len(b) else np.nan)
            for x, y in zip(i, j):
                lines.append(dict(binary=name, ratio=ratio, wave1=wa[x], wave2=wb[y],
                                  gap=abs(ea[x]-eb[y]), contrast=a[x]-b[y]))
        results.append(row)
    data = pd.DataFrame(results)
    counts = data.pivot(index='binary', columns='ratio', values='count')
    tab = data[data.ratio == 'FeSi'].set_index('binary')
    forecast = counts.join(tab[['offset', 'scatter']])
    forecast['eligible'] = (forecast.FeSi >= 4) & (forecast.NiCr >= 4)
    forecast['score'] = (forecast.offset / forecast.scatter).abs()
    top = forecast[forecast.eligible].score.idxmax()
    forecast['selected'] = forecast.index == top
    return forecast, data, pd.DataFrame(lines)


def save(table, filename):
    table.to_csv(ROOT / filename, index=False, float_format='%.10g')


def screen(m, s, lo, hi, n):
    """Rows are eligible binaries, columns are FeSi, NiCr, CoMn."""
    leader = np.argmax(abs(m[:, 0]) / s[:, 0])
    x, y, z = m.T
    primary = (np.abs(m[:, :2]) >= .06 - 1e-12) & (np.abs(m[:, :2]) >= 2*s[:, :2])
    stable = np.all((lo[:, :2]*m[:, :2] > 0) & (hi[:, :2]*m[:, :2] > 0), axis=1)
    agree = (x*y > 0) & (abs(y-x) <= .04 + 1e-12)
    third = (n[:, 2] < 2) | ((x*z > 0) & (abs(z-x) <= .06 + 1e-12))
    return leader, primary.all(axis=1) & stable & agree & third


def validate(forecast, data, lines):
    names = forecast.index[forecast.eligible]

    def array(col):
        return data.pivot(index='binary', columns='ratio', values=col).loc[names, RATIOS].to_numpy()

    m, s, lo, hi, n = map(array, ['offset', 'scatter', 'omit_min', 'omit_max', 'count'])
    k, passed = screen(m, s, lo, hi, n)
    assert names[k] == forecast.index[forecast.selected][0]
    distance = abs(m[:, 1] - m[k, 0])
    assert np.isfinite(distance).all()
    print('Error rank', np.count_nonzero(distance <= distance[k]+1e-12), 'of', len(names))
    print('Other passes', names[passed].tolist())
    print(data[data.binary == names[k]].to_string(index=False))
    params = load(1).set_index('Name')
    data['temperature_difference_K'] = data.binary.map({
        key: int(params.at[key+'A', 'Teff']) - int(params.at[key+'B', 'Teff'])
        for key in forecast.index})
    data['passes_cuts'] = data.binary.map(dict(zip(names, passed)))
    save(data, 'ratios.csv')
    save(lines, 'matches.csv')
    trials = []
    # Additive shifts in dex do not affect line matching, MAD or omission ordering.
    for model, response in [('metals', [1., 1., 1.]), ('iron', [1., 0., 0.]),
                             ('common', [0., 0., 0.])]:
        for shift in [-.20, -.10, -.06, .06, .10, .20]:
            for i, name in enumerate(names):
                delta = np.zeros_like(m)
                delta[i] = np.array(response)*shift
                winner, ok = screen(m+delta, s, lo+delta, hi+delta, n)
                trials.append(dict(model=model, dex=shift, binary=name, winner=names[winner],
                                   recovered=int(i == winner and ok[i] and
                                                 (m[i, 0]+delta[i, 0])*shift > 0)))
    trials = pd.DataFrame(trials)
    save(trials, 'trials.csv')
    print(trials.groupby(['model', 'dex']).recovered.sum().unstack())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--validate', action='store_true')
    valid = parser.parse_args().validate
    forecast, data, lines = analyze(valid)
    text = forecast.to_csv(float_format='%.10g')
    output = ROOT / 'forecast.csv'
    print(forecast[forecast.selected])
    if not valid:
        output.write_text(text)
        print('Eligible', forecast.eligible.sum())
        return
    if text != output.read_text():
        raise ValueError('Forecast changed')
    validate(forecast, data, lines)


if __name__ == '__main__':
    main()
