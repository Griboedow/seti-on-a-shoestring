"""Forecast the late W2 fluxes before comparing them with the published points."""
from itertools import product

import numpy as np
import pandas as pd

from archive import FMT, ROOT, checked
from continuous import polynomial, positive_integral
from envelope import GRIDS, METALS, coefficients, physical

LATE = np.array([2022., 2023.5])


def variation():
    temp, gravity = GRIDS['J1812']
    values = []
    for t, g, m in product(temp, gravity, METALS):
        a = coefficients('Spit36', 'quad', t, g, m)
        b = coefficients('Spit45', 'quad', t, g, m)
        if not physical(a) or not physical(b):
            continue
        values.append(positive_integral(polynomial(a)-polynomial(b)))
    return max(values), len(values)


def infrared():
    return pd.read_csv(checked('neowise.csv')).rename(
        columns={'half_year': 'date', 'flux_above_dip_vega22p5': 'y'})


def average(d):
    return d.y.mean(), np.linalg.norm(d.err)/len(d)


def main():
    data = infrared()
    trained = data[(data.band == 'W1') | (data.date < 2022.)]
    folded = [trained[trained.band == b].set_index('date') for b in ('W1', 'W2')]
    sources = []
    common = folded[0].index.intersection(folded[1].index)
    for name, mask in [('bright', (common >= 2015.) & (common < 2018.)),
                       ('dim', (common >= 2018.) & (common < 2020.))]:
        for band, records in enumerate(folded, 1):
            values = records.loc[common[mask]]
            y, err = average(values)
            sources.append(dict(state=name, band=band, n=len(values), value=y, error=err))
    anchors = pd.DataFrame(sources)
    print(anchors.round(3).to_string(index=False))
    h, k, l, m = anchors.value
    delta, n = variation()
    print('variation', delta, 'profiles', n)
    predictions = []
    for date in LATE:
        value = folded[0].loc[date]
        r = (value.y-l)/(h-l)
        pred = m+r*(k-m)
        predictions.append(dict(date=date, w1=value.y, e1=value.err, recovery=r, expected=pred,
                                delta=delta, profiles=n, tolerance90=delta*(1/.9+1/.9**2)*abs(k-m),
                                tolerance50=delta*6*abs(k-m)))
    out = pd.DataFrame(predictions)
    print(out.round(5).to_string(index=False))
    anchors.to_csv(ROOT/'anchors.csv', index=False, float_format=FMT)
    out.to_csv(ROOT/'w2_forecast.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
