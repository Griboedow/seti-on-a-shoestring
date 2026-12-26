"""Recompute both giants' visit depths and compare them to the optical forecasts."""
import numpy as np
import pandas as pd

import raw
from archive import FMT, ROOT
from envelope import loss
from giant import min_ir, region


def summarize(frame, band, halo=False):
    key = f'w{band}'
    flag = frame.cc_flags.str[band-1]
    good = flag.isin(['0', 'h'] if halo else ['0'])
    good &= frame.moon_masked.str[band-1] == '0'
    good &= (frame.sso_flg == 0) & (frame.qual_frame > 0) & (frame[key+'rchi2'] < 3)
    good &= np.isfinite(frame[key+'mpro']) & (frame[key+'sigmpro'] > 0)
    base = frame.loc[good & (frame.mjd < raw.BASELINE), key+'mpro'].median()
    labels = (frame.mjd.diff() >= 60.).cumsum()
    rows = []
    for _, group in frame.groupby(labels):
        take = group[good.loc[group.index]]
        mag = take[key+'mpro'].to_numpy()
        if len(mag) >= 3 and np.isfinite(base):
            rows.append(dict(mjd=take.mjd.median(), n=len(mag), depth=np.median(mag)-base,
                             scatter=1.4826*np.median(abs(mag-np.median(mag))), baseline=base))
    return pd.DataFrame(rows, columns=['mjd', 'n', 'depth', 'scatter', 'baseline'])


def match(frame, center):
    group = frame[abs(frame.mjd-center) <= 30.]
    if not len(group):
        return np.nan
    assert len(group) == 1
    return group.depth.iat[0]


def nearby(table, ix):
    d = table[ix]
    return np.nanmedian(d) if np.isfinite(d).sum() >= 3 else np.nan


def measure(target):
    raw.use(target)
    optical = pd.read_csv(ROOT/f'{raw.LABEL}_gaia.csv')
    comp = raw.field()
    near, far = np.array_split(np.argsort(comp.radius.to_numpy()), 2)
    controls = [raw.visit(i.Index+1, i.ra, i.dec) for i in comp.itertuples()]
    star = raw.visit()
    print(raw.LABEL, 'observations', len(star), 'controls', len(comp), flush=True)
    records, checks, power = [], [], []
    for band in (1, 2):
        clean = summarize(star, band)
        refs = [summarize(c, band) for c in controls]
        for halo in [False, True]:
            series = summarize(star, band, halo) if halo else clean
            for sample in series.itertuples():
                base = dict(star=raw.LABEL, band=band, halo=halo, mjd=sample.mjd, n=sample.n,
                            depth=sample.depth, scatter=sample.scatter, baseline=sample.baseline)
                corrections = np.array([match(c, sample.mjd) for c in refs])
                ok = np.isfinite(corrections)
                count = int(ok.sum())
                shift = np.nanmedian(corrections) if count >= 5 else np.nan
                change = 1.4826*np.nanmedian(abs(corrections-shift)) if count >= 5 else np.nan
                base.update(nref=count, zero=shift, dispersion=change, corrected=sample.depth-shift,
                            near=sample.depth-nearby(corrections, near),
                            far=sample.depth-nearby(corrections, far))
                records.append(base)
        visits = pd.DataFrame([r for r in records if r['band'] == band])
        quiet = (visits.mjd < raw.BASELINE) | (visits.mjd > (59600. if target == raw.FIRST else 59250.))
        for s in visits[region(visits, target)].itertuples():
            group = optical[abs(optical.mjd-s.mjd) <= 91.3]
            if not len(group):
                continue
            g = group.g.median()
            pred, stress = min_ir(np.array([g, g-.02]), band)
            for column in ('depth', 'corrected'):
                y = getattr(s, column)
                if not np.isfinite(y):
                    continue
                dilution = max(0., 1.-loss(y)/loss(pred)) if pred > 0 and y > 0 else np.nan
                check = dict(star=raw.LABEL, band=band, halo=s.halo, origin=column, mjd=s.mjd, n=s.n,
                             ng=len(group), g=g, forecast=pred, y=y, shortfall=pred-y,
                             stress_gap=stress-y-.02, dilution=dilution, nref=s.nref)
                checks.append(check)
                q = visits.loc[quiet & (visits.halo == s.halo), column].dropna().to_numpy()
                if len(q) >= 4 and pred > 0 and not s.halo:
                    cut = np.quantile(q, .9)
                    power.append(dict(star=raw.LABEL, band=band, origin=column, mjd=s.mjd,
                                      forecast=pred, threshold=cut, quiet=len(q), observed=y,
                                      exceeds=y > cut, ordinary=(q > cut).sum(),
                                      recovered=(q+pred > cut).sum()))
    return pd.DataFrame(records), pd.DataFrame(checks), pd.DataFrame(power)


def main():
    first = measure(raw.FIRST)
    second = measure(raw.SECOND)
    for name, a, b in zip(('visits', 'depths', 'power'), first, second):
        data = pd.concat([a, b], ignore_index=True)
        if name == 'depths':
            print(data[~data.halo].round(4).to_string(index=False))
        data.to_csv(ROOT/f'{name}.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
