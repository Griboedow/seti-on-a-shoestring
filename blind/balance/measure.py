"""Estimate long-baseline stellar losses and test their radiative predictions."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
sys.path.insert(0, str(ROOT.parent))
from download import optical

SOURCE = ('https://raw.githubusercontent.com/contardog/NotATechnosignatureSearch/'
          'fc257c9c3fd54f4edb7e94d61cc5b9a20b27bc2b/53candidates_allcol.csv')
KEY = '63efdd5df2f1b1a4a9d62ded586fa866a73f18b830f1f2cc6c437ca74bcf3c34'
BLOCKS = [58484, 59215, 59945, 60531]
K = .4 * np.log(10.)


def stellar():
    p = SCR / 'stellar.csv'
    if not p.exists():
        r = requests.get(SOURCE, timeout=90)
        r.raise_for_status()
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == KEY
    return pd.read_csv(p).set_index('Gaia DR3 source ID')


def prediction(t, f, heat=800):
    # At a given wavelength Planck prefactors cancel. Return mJy per unit loss.
    a = 14387.76877 / np.array([3.4, 4.6])
    return f * ((t / heat)**4 * np.expm1(a / t) / np.expm1(a / heat) - 1)


def summary(values, errors, floor):
    x = np.asarray(values)
    if not len(x):
        return np.nan, np.nan
    mid = np.median(x)
    spread = 1.4826 * np.median(np.abs(x - mid))
    return mid, np.hypot(floor, 1.253 * max(spread, np.median(errors)) / np.sqrt(len(x)))


def ztf(r):
    d = pd.read_csv(SCR / (r.field + '.csv'))
    d = d[(d.catflags == 0) & (d.magerr > 0) & (d.magerr <= .1)
          & d.mag.between(13, 20.5) & d.mjd.between(58484, 60530)].copy()
    d['day'] = np.floor(d.mjd)
    for (band, oid), g in d.groupby(['filtercode', 'oid']):
        sep = 3600 * np.hypot((g.ra.median() - r.ra) * np.cos(np.deg2rad(r.dec)),
                              g.dec.median() - r.dec)
        if sep <= 1.2 and band in ('zg', 'zr'):
            s = g.groupby('day')[['mag', 'magerr', 'mjd']].median()
            yield band[1], oid, s.mag, s.magerr, s.mjd


def blocks(c, oid, y, err, mjd):
    row = {c + '_id': str(oid)}
    for j, (lo, hi) in enumerate(zip(BLOCKS, BLOCKS[1:])):
        mask = (mjd >= lo) & (mjd < hi)
        row[f'{c}_n{j}'] = int(mask.sum())
        row[c+str(j)], row[c+'_e'+str(j)] = summary(
            y[mask], err[mask], .005 if c in ('g', 'r') else 0)
    return row


def build():
    a = stellar()
    ir = pd.read_csv(ROOT.parents[1] / 'switching/late_visits.csv')
    rows = []
    for r in optical().itertuples():
        s = a.loc[int(r.name)]
        row = dict(field=r.field, gaia=r.name, teff=s.teff_gspphot,
                   ra=r.ra, dec=r.dec, star1=309540 * 10**(-.4*s.mean_pred_W1_mag),
                   star2=171787 * 10**(-.4*s.mean_pred_W2_mag))
        choices = {}
        for c, oid, y, err, mjd in ztf(r):
            part = blocks(c, oid, y, err, mjd)
            rank = (min(part[c+'_n0'], part[c+'_n2']), len(y), -int(oid))
            if c not in choices or rank > choices[c]:
                row.update(part)
                choices[c] = rank
        v = ir[(ir.field == r.field) & (ir.slot == 0)]
        for j in ('1', '2'):
            row.update(blocks('w'+j+'_', 'NEOWISE', v['f'+j], v['e'+j], v.mjd))
        rows.append(row)
    d = pd.DataFrame(rows)
    n = [c+'_n'+i for c in ('g', 'r', 'w1_', 'w2_') for i in ('0', '2')]
    d[n] = d[n].fillna(0).astype(int)
    d['optical'] = d[n[:4]].min(axis=1) >= 12
    d['infrared'] = d[n[4:]].min(axis=1) >= 2
    return d


def evaluate(y, err, slope):
    # Optical losses in fractions and W1,W2 gains in mJy.
    r, g, w1, w2 = y
    sr, sg, e1, e2 = err
    p = slope[:, None] * r
    q = np.hypot(err[2:, None], np.hypot(slope[:, None]*sr, .20*p))
    optical_r = (r >= .03) & (r >= 3*sr)
    gray = optical_r & (g >= 2*sg) & (np.abs(g-r) <= max(.01, 2*np.hypot(sg, sr)))
    rise = (w1 >= 2*e1) & (w2 >= 2*e2)
    consistent = np.all(np.abs(y[2:]-p) <= 2*q, axis=0)
    return dict(fade=optical_r, gray=gray, rise=rise, match=consistent, passed=gray & rise & consistent)


def differences(row):
    y, e = [], []
    for c in ('r', 'g', 'w1_', 'w2_'):
        delta = row[c+'2'] - row[c+'0']
        error = np.hypot(row[c+'_e0'], row[c+'_e2'])
        if c in ('r', 'g'):
            error *= K*np.exp(-K*delta)
            delta = -np.expm1(-K*delta)
        y.append(delta)
        e.append(error)
    return np.array(y), np.array(e)


def score(b):
    rng = np.random.default_rng(180279)
    rows, sims = [], []
    signs = np.array([[1, 1, -1, -1]]*2 + [[1, -1, 1, -1]]*2)
    for _, x in b[b.optical & b.infrared].iterrows():
        y, e = differences(x)
        row = dict(field=x.field)
        f = np.array([x.star1, x.star2])
        for i, c in enumerate(('r', 'g', 'w1', 'w2')):
            row[c], row[c+'_error'] = y[i], e[i]
        slope = prediction(x.teff, f)
        row.update({k:v[0] for k, v in evaluate(y[:, None], e, slope).items()})
        for temp in (500, 800, 1200):
            p = prediction(x.teff, f, temp)*y[0]
            row[f'pred1_{temp}'], row[f'pred2_{temp}'] = p
        rows.append(row)
        for label, base in [('observed', y[:, None]*signs),
                            ('Gaussian', rng.normal(size=(4, 16384))*e[:, None])]:
            for step in (0., .03, .05, .10):
                for heat in ([0, 800] if step else [0]):
                    offset = step * np.r_[1., 1., slope * (heat > 0)]
                    scores = evaluate(base + offset[:, None], e, slope)
                    sims.append(dict(field=x.field, baseline=label, loss=step, heat_K=heat,
                                     **{k:v.mean() for k, v in scores.items()}))
    return pd.DataFrame(rows), pd.DataFrame(sims)


def save(d, name):
    d.to_csv(ROOT / (name+'.csv'), index=False, float_format='%.11g')


if __name__ == '__main__':
    b = build()
    d, s = score(b)
    for frame, name in [(b, 'blocks'), (d, 'test'), (s, 'recovery')]:
        save(frame, name)
    print(b.groupby(['optical','infrared']).size())
    print(d[['fade','gray','rise','passed']].sum())
    print(d.sort_values('r', ascending=False).head(5).iloc[:, :10].round(4).to_string(index=False))
    print(s.groupby(['baseline','loss','heat_K']).passed.mean().round(4))
