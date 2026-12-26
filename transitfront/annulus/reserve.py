"""Diagnose fixed predictions with the opposite assignment of observing sites."""
import numpy as np
import pandas as pd
from model import ROOT, events, read


def detail(test, j, event, part):
    rows = test.rows.copy()
    if not len(rows):
        return []
    for k in range(3):
        rows['w'] = test.matrix[j, k]
        rows['fraction'] = np.clip(rows.d, -1.5, 1.5)
        for (site, field, day), g in rows[rows.w > 0].groupby(['site', 'field', 'day']):
            mag = np.nan if g.mag.isna().all() else float(g.mag.median())
            yield dict(event=event, part=part, region=['inner_z', 'center', 'outer_z'][k],
                       site=site, field=field, day=day, n=len(g), t=g.t.median()-2400000.,
                       z=g.z.median(), weight=g.w.sum(), d=np.average(g.fraction, weights=g.w),
                       median=g.d.median(), mag=mag, fwhm=g.fwhm.median(), secz=g.secz.median(),
                       sky=g.sky.median(), uncertainty=g.sigma.median())


def run():
    assigned = pd.read_csv(ROOT/'predictions.csv').set_index('event')
    post = pd.read_csv(ROOT/'post.csv').set_index('event')
    color = pd.read_csv(ROOT/'color.csv').set_index('event')
    records, notes, details = [], [], []
    checks = [(False, 'pre', 'AS_before'), (False, 'post', 'C_after'),
              (True, 'post', 'C_before'), (True, 'pre', 'AS_after'), (False, 'V', 'V')]
    for r in events().itertuples():
        if r.event not in assigned.index:
            continue
        j = int(assigned.at[r.event, 'template'])
        for reverse, part, label in checks:
            test, report = read(r, part, reverse=reverse)
            measurements = test.measure()
            out = test.report(j, measurements)
            if not reverse:
                fixed = dict(pre=assigned, post=post, V=color)[part].loc[r.event]
                for key in ['left', 'center', 'right', 'score']:
                    assert np.isclose(out[key], fixed[key], equal_nan=True)
            notes.extend([dict(item, part=label) for item in report])
            records.append(dict(event=r.event, part=label, **out))
            if r.event.endswith(('0671', '1083')):
                details.extend(detail(test, j, r.event, label))
    for name, result in [('reserve', records), ('calibration', notes), ('field_nights', details)]:
        table = pd.DataFrame(result)
        if name == 'reserve':
            print(table[['event', 'part', 'covered', 'match', 'left', 'center', 'right']].round(3).to_string(index=False))
        table.to_csv(ROOT/f'{name}.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    run()
