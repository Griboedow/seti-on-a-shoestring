"""Exploratory field, timing and second-band checks after the primary decision."""
from pathlib import Path
import io
import tarfile

import numpy as np
import pandas as pd

from search import ROOT, SCR, SPLINE, EDGE, sample, load, projection, weighted, fit, combine


def primary_v(stars):
    with tarfile.open(SCR / 'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            code = Path(member.name).stem
            if code not in stars or not member.name.startswith('phot/V/'):
                continue
            r = stars[code]
            t, m, e = np.loadtxt(io.BytesIO(archive.extractfile(member).read()), ndmin=2).T
            p = ((t-r.epoch) / r.p + .5) % 1 - .5
            w = (m > 10) & (m < 25) & (e > 0) & (e <= .10) & (abs(p) <= EDGE)
            yield code, (m[w], np.maximum(e[w], .005), p[w], projection(t[w], r)/r.p)


def predict(i, v):
    _, m, err, p, q = i
    target, sigma, phase, delay = v
    results = []
    for a in (0, 1):
        template, _ = weighted(SPLINE(p - a*q), m, 1/err**2)
        curve = SPLINE(phase-a*delay) @ template
        design = np.column_stack([curve, np.ones(len(curve))])
        scale, _ = weighted(design, target, 1/sigma**2)
        results.append((design @ scale-target)/sigma)
    return dict(n=len(target), chi2_heliocentric=np.sum(results[0]**2),
                chi2_geocentric=np.sum(results[1]**2), separation=np.linalg.norm(results[0]-results[1]))


def main():
    chosen = set(pd.read_csv(ROOT / 'predictions.csv').id)
    checks = pd.read_csv(ROOT / 'checks.csv')
    covered = set(checks[checks.covered].id)
    stars = {k: v for k, v in sample().items() if k in covered}
    ids = pd.read_csv(SCR / 'ident.dat', sep=r'\s+', header=None, usecols=[0, 4], names=['id', 'field'])
    fields = ids.set_index('id').field.str.split('.').str[0].to_dict()
    phases, controls, i_data = [], [], {}
    for r, halves in load(True):
        if r.id in covered:
            i_data[r.id] = [np.concatenate(a) for a in zip(halves[0][0], halves[1][0])]
            for j, pair in enumerate(halves):
                alternative = [fit((*v[:4], projection(v[0]+365.25/4, r)/r.p)) for v in pair]
                phases.append(dict(id=r.id, late=bool(j), field=fields[r.id], **combine(*alternative)))
        if fields[r.id] == 'SMC720' and r.id not in chosen:
            for j, pair in enumerate(halves):
                result = combine(*map(fit, pair))
                if result:
                    controls.append(dict(late=bool(j), **result))
    comparison = [dict(id=code, **predict(i_data[code], v)) for code, v in primary_v(stars)]
    pooled = pd.DataFrame(controls).groupby('late').agg(
        n=('score', 'size'), median_primary=('primary', 'median'), median_secondary=('secondary', 'median'),
        eligible=('good', 'sum'), above_threshold=('passed', 'sum')).reset_index()
    for name, result in [('v', pd.DataFrame(comparison)), ('shifted', pd.DataFrame(phases)),
                         ('neighbors', pooled)]:
        print(result.to_string(index=False))
        result.to_csv(ROOT / f'{name}.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    main()
