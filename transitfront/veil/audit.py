"""Audit the effects of the reported 2011 dip and updated deep ZTF photometry."""
import numpy as np
import pandas as pd

from archive import FMT, ROOT, checked
from forecast import baseline, photometry, red_anchor, predict
from shared import constraints, feasible, system


def main():
    raw = photometry()
    close = pd.read_csv(ROOT/'quick.csv')
    assert close.date.min() > 59000.
    ps = pd.read_csv(checked('ps1.csv'))
    dip = ps[(ps.yr >= 2011.) & (ps.yr < 2012.) & (ps.b == 'g')].sort_values('d')
    print('2011 g dimming and comparison offsets')
    print(dip[['yr', 'd', 'off', 'n']].round(4).to_string(index=False))
    stack = pd.read_csv(checked('ztf_stacks.csv'))
    r = stack[(stack.band == 'r') & (stack.year == 2018)].mag.item()
    point = raw[(raw.year >= 2011) & (raw.year < 2012) & (raw.survey == 'PS1')]
    print('PS1 records in 2011', point.groupby('band').size())
    profiles = constraints()
    rows = []
    for skip, replace in [(False, False), (True, False), (False, True), (True, True)]:
        data = raw.drop(index=point.index) if skip else raw.copy()
        if replace:
            # The only 2018 quantity used here is the deep anchor median.
            data.loc[(data.year >= 2018) & (data.year < 2019) & (data.band == 'zr'), 'mag'] = r
        row = dict(drop_2011=skip, stack=replace, base_g=baseline(data, 'g'), base_r=baseline(data, 'r'),
                   r_anchor=red_anchor(data))
        forecast = predict(data, close.r.values)
        excess = close.g-row['base_g']-forecast['max_g_depth']
        row.update(positive=(excess > 0).sum(), median=np.median(excess))
        for extra in (0., .02, .05):
            problem = system(close, 2, extra, data)
            outer = feasible(problem, profiles.max(axis=0))
            count = 0 if not outer else sum(feasible(problem, limit) for limit in profiles)
            row[f'allowed_{extra:.2f}'] = count
        print(row, flush=True)
        rows.append(row)
    result = pd.DataFrame(rows)
    result.to_csv(ROOT/'audit.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
