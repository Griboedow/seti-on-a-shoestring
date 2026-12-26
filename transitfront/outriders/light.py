"""Measure the frozen exterior dip pair, preserving independent transit groups."""
import numpy as np
import pandas as pd
from scipy.stats import binom

from archive import ROOT
from measure import datasets
from shadow import OFFSETS
from velocity import FMT


def forecast():
    original = pd.read_csv(ROOT/'velocity.csv')
    chosen = original[original.selected]
    assert len(chosen) == 1
    j = int(chosen.index[0])
    assert np.isclose(OFFSETS[j], chosen.offset.iat[0])
    return j, chosen.opacity.iat[0]


def campaigns(series):
    return {'TESS_1': [s for s in series if s.band == 'TESS' and s.orbit < 2500],
            'TESS_2': [s for s in series if s.band == 'TESS' and s.orbit >= 2500],
            'Bakos': [s for s in series if s.band == 'Bakos']}


def partial(data, j):
    design = np.vstack([c.split[:, j, :] for c in data])
    y = np.concatenate([c.residual for c in data])
    return np.linalg.lstsq(design, y, rcond=None)[0]


def upper_median(tau):
    n = len(tau)
    coverage = binom.cdf(np.arange(n), n, .5)
    valid = np.flatnonzero(coverage >= .975)
    if not len(valid):
        return np.nan, np.nan
    i = valid[0]
    return np.sort(tau)[i], coverage[i]


def evaluate(name, data, j, expected):
    tau = np.array([c.estimate[j] for c in data])
    npos = np.sum(tau > 0)
    p = binom.sf(npos-1, len(tau), .5)
    upper, coverage = upper_median(tau)
    leading, trailing = partial(data, j)
    median = np.median(tau)
    passed = expected/2 <= median <= 2*expected and p <= .01 and min(leading, trailing) > 0
    if name == 'Bakos':
        upper, coverage, p, passed = np.nan, np.nan, np.nan, None
    return dict(campaign=name, offset=OFFSETS[j], series=len(tau), events=len(set(c.raw.orbit for c in data)),
                n=sum(len(c.raw.raw) for c in data), exterior=sum(len(c.t) for c in data),
                positive=npos, sign_tail=p, median=median, upper=upper, coverage=coverage,
                leading=leading, trailing=trailing, passed=passed)


if __name__ == '__main__':
    ix, expected = forecast()
    by_event, by_campaign, planets = [], [], []
    for group, series in campaigns(datasets(False)).items():
        cuts = [s.exterior() for s in series]
        by_campaign.append(evaluate(group, cuts, ix, expected))
        for cut in cuts:
            s = cut.raw
            by_event.append(dict(group=group, label=s.label, orbit=s.orbit, n=len(s.times), exterior=len(cut.t),
                                 opacity=cut.estimate[ix], rms_flux=np.std(cut.residual/cut.w),
                                 nominal_error=1/np.sqrt(cut.denom[ix])))
    planets = pd.DataFrame([s.planet() for s in datasets(True)+datasets(False)])
    events = pd.DataFrame(by_event)
    results = pd.DataFrame(by_campaign)
    print(results.round(6).to_string(index=False))
    print(planets.groupby('band')[['observed_scale', 'cosine']].agg(['min', 'median', 'max']))
    print(events[events.group == 'Bakos'].round(6).to_string(index=False))
    for label, frame in [('planet', planets), ('event', events), ('campaign', results)]:
        frame.to_csv(ROOT/f'{label}.csv', index=False, float_format=FMT)
