"""Prepare weighted exterior series and matched template projections."""
from dataclasses import dataclass

import numpy as np

from archive import files, get
from shadow import K, SPEED, phase, screens, template


@dataclass
class Series:
    band: str
    label: str
    orbit: int
    times: np.ndarray
    raw: np.ndarray
    err: np.ndarray
    mask: float
    exposure: float

    def exterior(self, extra=0., lag=0., limb=None, trend=True):
        keep = abs(self.times) > self.mask+extra
        t = self.times[keep]
        f = self.raw[keep]
        error = self.err[keep]
        if self.band == 'HARPS':
            y = f+K*np.sin(SPEED*t)
        else:
            median = np.median(f)
            y = f/median-1
            error = error/median
        w = 1/np.maximum(error, .5*np.median(error))
        features = [np.ones_like(t)]
        if trend:
            features.append(t)
        nuisance = np.column_stack(features)*w[:, None]
        proj = np.eye(len(t))-nuisance @ np.linalg.pinv(nuisance)
        pair = screens(t-lag, self.band, self.exposure, limb=limb)
        split = ((proj*w) @ pair.reshape(len(t), -1)).reshape(pair.shape)
        detrended = proj @ (w*y)
        return Exterior(self, t, y, w, proj, detrended, split)

    def planet(self):
        cut = self.exterior()
        if self.band == 'HARPS':
            y = self.raw+K*np.sin(SPEED*self.times)
            error = self.err
        else:
            median = np.median(self.raw[abs(self.times) > self.mask])
            y = self.raw/median-1.
            error = self.err/median
        trend = np.polyfit(cut.t, cut.y, 1, w=cut.w)
        corrected = y-np.polyval(trend, self.times)
        trial = template(self.times, self.band, self.exposure)
        active = abs(self.times) <= self.mask
        a, b = corrected[active]/error[active], trial[active]/error[active]
        return dict(band=self.band, label=self.label, n=len(y), exterior=len(cut.t),
                    observed_scale=a@b/(b@b), cosine=a@b/np.sqrt((a@a)*(b@b)))


@dataclass
class Exterior:
    raw: Series
    t: np.ndarray
    y: np.ndarray
    w: np.ndarray
    proj: np.ndarray
    residual: np.ndarray
    split: np.ndarray

    @property
    def design(self):
        return self.split.sum(axis=2)

    @property
    def denom(self):
        return np.sum(self.design**2, axis=0)

    @property
    def estimate(self):
        return self.design.T @ self.residual/self.denom


def datasets(harps):
    records = []
    for row in files():
        rvfile = row['url'].endswith('.txt')
        if harps != rvfile:
            continue
        path = get(row)
        params = dict(delimiter=',', skiprows=2) if harps else {}
        time, y, e = np.loadtxt(path, usecols=(0, 1, 2), unpack=True, **params)
        ok = np.isfinite(time+y+e) & (e > 0)
        t, y, e = time[ok], y[ok], e[ok]
        order = np.argsort(t)
        epoch, dt = phase(t[order])
        for number in np.unique(epoch):
            ix = epoch == number
            values = [dt[ix], y[order][ix], e[order][ix]]
            if harps:
                key = path.name.split('at')[0]
                mask, exposure = (61., 10.) if key == 'night_1' else (58., 5.)
                records.append(Series('HARPS', key, number, values[0], values[1]*1000.,
                                      values[2]*1000., mask, exposure))
            elif 'TESS' in path.name:
                records.append(Series('TESS', f'transit_{number}', number, *values, 57., 2.))
            else:
                records.append(Series('Bakos', path.name.split('_')[1], number, *values, 57., 1.))
    return records
