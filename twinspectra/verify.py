"""Small independent checks on the neutral-line test."""
from itertools import combinations, permutations

import numpy as np
import pandas as pd

from metals import ROOT, match, measure, screen


def test():
    # Exhaustive tiny matching problems, including ties and unmatched lines.
    rng = np.random.default_rng(108)
    for _ in range(50):
        a, b = rng.normal(size=(2, 4))
        options = []
        for n in range(5):
            for i in combinations(range(4), n):
                for j in permutations(range(4), n):
                    gaps = abs(a[list(i)] - b[list(j)])
                    if (gaps <= .6).all():
                        options.append((-n, gaps.sum()))
        i, j = match(a, b)
        np.testing.assert_allclose((-len(i), abs(a[i]-b[j]).sum()), min(options))
    ratios = pd.read_csv(ROOT / 'ratios.csv').set_index(['binary', 'ratio'])
    matches = pd.read_csv(ROOT / 'matches.csv')
    assert matches.gap.max() <= .6 and len(matches) == ratios['count'].sum()
    for key, g in matches.groupby(['binary', 'ratio']):
        assert g.wave1.is_unique and g.wave2.is_unique
        v = g.contrast.to_numpy()
        row = ratios.loc[key]
        assert len(v) == row['count']
        np.testing.assert_allclose(measure(v)[:2], [row.offset, row.scatter], atol=1e-9)
        if len(v) > 1:
            estimates = [np.median(np.delete(v, k)) for k in range(len(v))]
            np.testing.assert_allclose([min(estimates), max(estimates)],
                                       [row.omit_min, row.omit_max], atol=1e-9)
    m = np.array([[.09, .09, .09], [-.08, .08, .08], [.1, .1, -.1]])
    leader, ok = screen(m, np.full_like(m, .02), m, m, np.full_like(m, 4))
    assert leader == 2 and list(ok) == [True, False, False]
    f = pd.read_csv(ROOT / 'forecast.csv')
    assert list(f[f.selected].binary) == ['WB05'] and f.eligible.sum() == 24
    assert ratios.passes_cuts.sum() == 0
    t = pd.read_csv(ROOT / 'trials.csv')
    assert len(t) == 432 and t[t.model != 'metals'].recovered.sum() == 0
    assert list(t[t.model == 'metals'].groupby('dex').recovered.sum()) == [9, 8, 1, 1, 6, 9]
    print('Checks passed for 608 line matches and 432 replays.')


if __name__ == '__main__':
    test()
