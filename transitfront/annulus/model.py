"""Measure the fraction of a point lens's excess missing in three fixed regions."""
from pathlib import Path
import io
import re
import tarfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent/'scratch/gain'
SITES = {'A': 10., 'S': 2., 'C': -4.}
CENTER = np.repeat(3.45+.15*np.arange(21), 2)
WIDTH = np.tile([.6, 1.2], 21)
EDGES = np.column_stack([CENTER-WIDTH/2, CENTER+WIDTH/2])
COEF = np.array([-.5, 1., -.5])
CHOICES = np.arange(len(CENTER))


def events():
    meta = pd.read_csv(ROOT.parent/'gain/selection.csv').iloc[:130]
    files = pd.read_csv(ROOT.parent/'gain/files.csv')
    assert set(meta.code+'.tar.gz') == set(files.loc[files.local.str.endswith('tar.gz'), 'local'])
    return meta


def excess(u):
    # Rationalized A - 1 avoids cancellation in the outer wings.
    denom = u*np.sqrt(u*u+4)
    return 4/(denom*(u*u+2+denom))


def radius(u0, z):
    u = u0*np.hypot(1., z)
    return 2/(np.hypot(u, 2.)+u)


def calibrate(z, y, error, u0, blue):
    near = (z >= .25) & (z <= 1.75)
    far = (z >= 8.5) & (z <= 35)
    report = dict(near=near.sum(), far=far.sum(), accepted=False)
    if near.sum() < (2 if blue else 5) or far.sum() < (3 if blue else 10):
        return report, None
    cal = near | far
    sigma = np.maximum(error, .5*np.median(error[cal]))
    x = excess(u0*np.hypot(1., z))
    X = np.column_stack([np.ones(cal.sum()), x[cal]])
    w = 1/sigma[cal]
    for _ in range(5):
        b, s = np.linalg.lstsq(X*w[:, None], y[cal]*w, rcond=None)[0]
        residual = (y[cal]-b-s*x[cal])/sigma[cal]
        w = np.sqrt(np.minimum(1., 3/np.maximum(abs(residual), 1e-8)))/sigma[cal]
    scale = max(1., 1.4826*np.median(abs(residual-np.median(residual))))
    report.update(b=b, s=s, scale=scale)
    if s <= 0 or not np.isfinite(b+s+scale):
        return report, None
    keep = (z >= 2.17) & (z <= 7.73)
    report.update(accepted=True, n=keep.sum())
    lens = s*x[keep]
    return report, (keep, (b+lens-y[keep])/lens, scale*sigma[keep]/lens)


def read(r, part, reverse=False, mask_only=False):
    """I pre = South Africa/Australia before t0. I post = Chile after t0."""
    blue = part == 'V'
    allowed = {'pre': 'AS', 'post': 'C', 'V': 'ASC'}[part]
    if reverse and blue:
        raise ValueError('V already includes both wings')
    data, reports = [], []
    with tarfile.open(SCR/f'{r.code}.tar.gz') as archive:
        for member in archive:
            token = re.fullmatch(r'KMT([ASC])(\d+)_([IV])\.pysis', Path(member.name).name)
            if not token or token[1] not in allowed or (token[3] == 'V') != blue:
                continue
            if not member.isfile() or not member.size:
                continue
            site, field = token[1], int(token[2])
            raw = archive.extractfile(member).read().splitlines()
            for sign in ([-1, 1] if blue else [-1] if part == 'pre' else [1]):
                if reverse:
                    sign = -sign
                t0 = 2400000+r.t0
                lines = [line for line in raw if line.strip() and not line.startswith(b'#')
                         and sign*(float(line.split()[0])-t0) > 0]
                if not lines:
                    continue
                # V files omit the magnitude columns in this release.
                ncol = len(lines[0].split())
                assert ncol in (6, 8)
                t, diff, err, fwhm, sky, secz = np.loadtxt(io.BytesIO(b'\n'.join(lines)),
                    usecols=[0, 1, 2, ncol-3, ncol-2, ncol-1], ndmin=2).T
                if ncol == 8:
                    mag = np.loadtxt(io.BytesIO(b'\n'.join(lines)), usecols=[3], ndmin=1)
                else:
                    mag = np.full(len(t), np.nan)
                # pySIS stores reference minus observed flux.
                y = -diff
                valid = np.isfinite(t+y+err) & (err > 0) & (fwhm > 0) & (fwhm <= 9)
                valid &= (secz >= 1) & (secz <= 2.5)
                z = sign*(t[valid]-t0)/r.ts
                measured = y[valid].copy()
                if mask_only:
                    # Calibration uses only z <= 1.75 or z >= 8.5.
                    measured[(z > 1.75) & (z < 8.5)] = 0.
                    mag[:] = np.nan
                info, measurements = calibrate(z, measured, err[valid], r.u, blue)
                reports.append(dict(event=r.event, part=part, site=site, field=field,
                                    sign=sign, good=len(z), **info))
                if measurements is None:
                    continue
                keep, d, noise = measurements
                day = np.floor(t[valid][keep]+SITES[site]/24).astype(int)
                data.append(pd.DataFrame(dict(z=z[keep], d=d, sigma=noise, day=day,
                                   sign=sign, field=field, site=site,
                                   fwhm=fwhm[valid][keep], sky=sky[valid][keep],
                                   secz=secz[valid][keep], t=t[valid][keep],
                                   mag=mag[valid][keep], y=measured[keep], sigma_y=err[valid][keep])))
    values = (pd.concat(data, ignore_index=True) if data else
              pd.DataFrame(columns=['z', 'd', 'sigma', 'day', 'sign', 'field', 'site']))
    return Measures(values, part), reports


def upper_rank(values, seed):
    v = np.asarray(values)
    observed = v.sum()-1e-12
    if len(v) > 32:
        rng = np.random.default_rng(seed)
        scores = rng.choice([-1., 1.], size=(65535, len(v))) @ v
        return (1+np.sum(scores >= observed))/65536

    def sums(x):
        a = np.zeros(1)
        for t in x:
            a = np.r_[a+t, a-t]
        return a

    k = len(v)//2
    a, b = sums(v[:k]), np.sort(sums(v[k:]))
    return np.sum(len(b)-np.searchsorted(b, observed-a))/(len(a)*len(b))


class Measures:
    def __init__(self, rows, part):
        self.rows, self.part = rows, part
        self.z = z = rows.z.to_numpy(float)
        self.d = rows.d.to_numpy(float)
        self.counts = np.zeros((len(CENTER), 3), int)
        self.errors = np.full((len(CENTER), 3), np.inf)
        self.matrix = np.zeros((len(CENTER), 3, len(z)))
        self.mask = np.zeros(len(CENTER), bool)
        if not len(rows):
            self.groups = np.empty(0, int)
            return
        w = 1/np.maximum(rows.sigma.to_numpy(float), .05)**2
        site = rows.site.to_numpy(str)
        self.groups = np.unique(rows.day.to_numpy(int)+np.array(
            [10000000*ord(k) for k in site]), return_inverse=True)[1]
        for j, (lo, hi) in enumerate(EDGES):
            regions = [(z >= lo-.675) & (z <= lo-.075),
                       (z >= lo) & (z <= hi), (z >= hi+.075) & (z <= hi+.675)]
            for k, used in enumerate(regions):
                if not used.any():
                    continue
                n = self.groups[used]
                total = np.bincount(n, w[used])
                group_w = np.minimum(total, 1/.06**2)
                self.counts[j, k] = np.count_nonzero(total)
                self.errors[j, k] = 1/np.sqrt(group_w.sum())
                self.matrix[j, k, used] = (w[used]/total[n])*(group_w[n]/group_w.sum())
            coverage = self.counts[j].min() >= (1 if part == 'V' else 2)
            precise = self.errors[j].max() <= (.25 if part == 'V' else .2)
            multiple = part != 'pre' or len(np.unique(site[regions[1]])) == 2
            self.mask[j] = coverage and precise and multiple

    def measure(self, addition=0.):
        flux = np.clip(self.d+addition, -1.5, 1.5)
        full = flux.reshape(1, -1) if flux.ndim == 1 else flux
        mat = self.matrix.reshape(len(CENTER)*3, len(self.d))
        means = (full @ mat.T).reshape(len(full), len(CENTER), 3)
        score = (means @ COEF) / np.linalg.norm(self.errors*COEF, axis=1)
        a, b, c = means.transpose(2, 0, 1)
        if self.part == 'V':
            valid = self.mask & (abs(b-.5) <= .35) & (abs(a) <= .35) & (abs(c) <= .35)
            valid &= (means @ COEF) >= .15
        else:
            valid = self.mask & (abs(b-.5) <= .20) & (abs(a) <= .20) & (abs(c) <= .20)
            valid &= (b-a >= .20) & (b-c >= .20) & (score >= 3)
        return means, np.where(self.mask, score, np.nan), valid

    def rank(self, j, seed, addition=0.):
        if not self.mask[j]:
            return np.nan
        contrast = (COEF @ self.matrix[j])*np.clip(self.d+addition, -1.5, 1.5)
        night = np.bincount(self.groups, contrast)
        return upper_rank(night[night != 0], seed)

    def report(self, j, measured):
        means, score, valid = measured
        out = dict(n=len(self.d), trials=int(self.mask.sum()), covered=False, match=False, score=np.nan)
        if j >= 0:
            out.update(covered=bool(self.mask[j]), match=bool(valid[0, j]), score=score[0, j])
            for i, key in enumerate(['left', 'center', 'right']):
                n = self.counts[j, i]
                out.update({f'n_{key}': n, key: means[0, j, i] if n else np.nan,
                            f'err_{key}': self.errors[j, i] if n else np.nan})
        return out


def choose(measured):
    _, score, valid = measured
    # Template order already breaks ties by lower z, then smaller width.
    eligible = np.where(valid.any(axis=1)[:, None], valid, np.isfinite(score))
    winners = np.argmax(np.where(eligible, score, -np.inf), axis=1)
    return np.where(eligible.any(axis=1), winners, -1)
