"""Run the historical OGLE-III and half-cycle alias checks at frozen positions."""
import io
from types import SimpleNamespace
import tarfile

import numpy as np
import pandas as pd
from archives import OLD
from controls import shapes
from model import ROOT, SCR, FMT, Series, load, stars
from photospheres import PARAM, leaders
from validate import color, later


def older(targets):
    ids = {x.replace('ECL-0', 'ECL-'): x for x in targets}
    previous = {line.split()[0]: line.split() for line in (OLD/'ident.dat').read_text().splitlines()}
    recent = {line.split()[0]: line.split() for line in (SCR/'ident.dat').read_text().splitlines()}
    for key, name in ids.items():
        assert recent[name][5] == '.'.join(previous[key][1:3])
        assert previous[key][4] == recent[name][2]
    cat = pd.read_csv(OLD/'ecl.dat', sep=r'\s+', usecols=range(5), header=None,
                      names='id i v p epoch'.split(), na_values='-').set_index('id')
    with tarfile.open(OLD/'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            parts = member.name.split('/')
            if not member.isfile() or len(parts) != 3:
                continue
            key, band = parts[2].split('.')[0], parts[1]
            if key not in ids or band not in ('I', 'V'):
                continue
            r = cat.loc[key]
            t, mag, error = np.loadtxt(io.BytesIO(archive.extractfile(member).read()), ndmin=2).T
            use = (mag > 10) & (mag < 25) & (error > 0) & (error <= .12)
            f = 10.**(-.4*(mag[use]-(r.v if band == 'V' else r.i)))
            e = f*error[use]*(.4*np.log(10))
            yield ids[key], band, r, t[use]+2450000, f, e


def flipped(r):
    assert r.phase == .5 and r.w1 == r.w2
    return SimpleNamespace(**dict(r._asdict(), lag=(r.lag+.5) % 1., e1=r.e2, e2=r.e1))


def main():
    targets = leaders()
    current = stars()
    times = {key: data.t.min() for key, data in load('early', targets)}
    params = pd.read_csv(ROOT/'disks.csv').set_index('id')
    checks, disks, alias = [], [], []
    for key, band, old, t, f, e in older(targets):
        r, new = targets[key], current[key]
        assert max(t) < times[key]
        for clock, p, ref in [('IV', new.p, new.epoch), ('III', old.p, old.epoch+2450000)]:
            data = Series(t, ((t-ref)/p) % 1., f, e)
            fit = later(data, r) if band == 'I' else color(data, r)
            checks.append(dict(epoch='III', band=band, clock=clock, n=len(f), start=t.min(),
                                stop=t.max(), first_iv=times[key], **fit))
            if data.df > 4:
                res = shapes(data, r, params.loc[key, PARAM].to_numpy(float), 'disk')[0]
                disks.append(dict(id=key, band=band, clock=clock, **res))
            if band == 'V' and r.phase == .5 and r.w1 == r.w2:
                alias.append(dict(epoch='III', clock=clock, lag=flipped(r).lag,
                                  **color(data, flipped(r))))
    for key, data in load('V', targets):
        r = targets[key]
        if r.phase == .5 and r.w1 == r.w2:
            alias.append(dict(epoch='IV', clock='IV', lag=flipped(r).lag, **color(data, flipped(r))))
    for name, result in [('history', checks), ('old_profiles', disks), ('ambiguity', alias)]:
        df = pd.DataFrame(result)
        print(df.round(4).to_string(index=False))
        df.to_csv(ROOT/f'{name}.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
