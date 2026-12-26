"""Diagnose why omitting a local velocity slope raises the apparent opacity."""
import csv

import numpy as np
import pandas as pd

from archive import ROOT, get
from light import campaigns
from measure import Series, datasets
from shadow import OFFSETS, phase
from velocity import FMT


def series():
    data = {'white': datasets(True), 'blue': [], 'red': [], 'PyORBIT': []}
    with (ROOT/'extra_files.csv').open() as f:
        for record in csv.DictReader(f):
            path = get(record)
            carm = path.suffix == '.txt'
            t, v, err = np.loadtxt(path, usecols=(0, 1, 2), unpack=True, delimiter=',' if carm else None)
            assert np.all(np.isfinite(t+v+err)) and np.min(err) > 0
            number, dt = phase(t)
            assert np.ptp(number) == 0
            if carm:
                label = path.name.split('at')[0]
                key = 'blue' if '377.96' in path.name else 'red'
                v, err = v*1000., err*1000.
            else:
                key = 'PyORBIT'
                label = 'night_2' if number[0] == 159 else 'night_3'
            mask, exposure = (61., 10.) if label == 'night_1' else (58., 5.)
            data[key].append(Series('HARPS', label, number[0], dt, v, err, mask, exposure))
    data['white_2007'] = data['white'][1:]
    return data


def measurements(name, records):
    limb = {'blue': (.75, .1), 'red': (.5, .15)}.get(name, None)
    all_rows = []
    terms = []
    j = 2
    for s in records:
        raw = s.exterior(limb=limb, trend=False)
        adjusted = s.exterior(limb=limb)
        far = abs(raw.t) > (80+s.exposure*.5)
        coef = np.polyfit(raw.t[far], raw.y[far], 1, w=raw.w[far])
        drift = raw.proj @ (raw.w*np.polyval(coef, raw.t))
        template = raw.design[:, j]
        vectors = [template @ raw.residual, template @ drift, raw.denom[j],
                   adjusted.design[:, j] @ adjusted.residual, adjusted.denom[j]]
        terms.append(vectors)
        all_rows.append(dict(channel=name, series=s.label, offset=OFFSETS[j], exterior=len(raw.t),
                             far=sum(far), drift_mps_hour=coef[0]*60, apparent=raw.estimate[j],
                             trend_alone=vectors[1]/vectors[2], adjusted=adjusted.estimate[j]))
    total = np.sum(terms, axis=0)
    all_rows.append(dict(channel=name, series='pooled', offset=OFFSETS[j],
                         exterior=sum(r['exterior'] for r in all_rows), far=sum(r['far'] for r in all_rows),
                         drift_mps_hour=np.nan, apparent=total[0]/total[2],
                         trend_alone=total[1]/total[2], adjusted=total[3]/total[4]))
    return all_rows


if __name__ == '__main__':
    rows, checks = [], []
    for key, group in series().items():
        rows.extend(measurements(key, group))
    for group, records in campaigns(datasets(False)).items():
        if group != 'Bakos':
            slopes = np.stack([s.exterior().estimate for s in records])
            for i, d in enumerate(OFFSETS):
                checks.append(dict(group=group, spacing=d, median=np.median(slopes[:, i]),
                                   positive=np.sum(slopes[:, i] > 0)))
    for label, results in [('trend', rows), ('other', checks)]:
        table = pd.DataFrame(results)
        print(table.round(5).to_string(index=False))
        table.to_csv(ROOT/f'{label}.csv', index=False, float_format=FMT)
