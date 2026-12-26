"""Measure whether a fixed edge caps angular and photometric diameters at the same x."""
import sys

import numpy as np
import pandas as pd
from archive import ROOT
from train import FMT, model, phase, observe

CAPS = np.array([.55, .70, .85])
TEST = 65535
BANDS = ('diam', 'k')


def photometric(mag, error, temp, wavelength=2.16e-6):
    # theta is proportional to the square root of flux / surface brightness.
    exponent = 1.438776877e-2/(wavelength*temp)
    diameter = 10.**(-.2*mag)*np.sqrt(np.expm1(exponent))
    diameter /= np.median(diameter)
    return diameter, diameter*(.2*np.log(10))*error


def signs(nights, count, seed):
    return 2*np.random.default_rng(seed).integers(2, size=(nights, count), dtype=np.int8)-1


def ranks(null, observed):
    threshold = np.searchsorted(np.sort(null), np.asarray(observed)-1.e-10)
    return (len(null)+1-threshold)/(1+len(null))


class Scan:
    def __init__(self, band, spectra, offset=0., baseline=True, custom=None, wavelength=2.16e-6):
        self.band = band
        self.t, y, error, length = observe(band) if custom is None else custom
        self.nights, self.groups = np.unique(np.floor(self.t), return_inverse=True)
        self.phase = phase(self.t, spectra.clock)
        p = self.phase+offset
        self.x = spectra.displacement(p)
        increasing = spectra.velocity(p) < spectra.vrad[0]
        self.temp = spectra.temperature(self.phase)
        nuisance = [np.ones_like(self.t)]
        if band == 'k':
            y, error = photometric(y, error, self.temp, wavelength)
        elif baseline:
            nuisance.append((250./length)**2-1.)
        self.y, self.length = y, length
        weight = 1/error**2
        total = np.bincount(self.groups, weight)
        max_weight = 1/np.median(error)**2
        self.w = np.sqrt(weight*np.minimum(1., max_weight/total[self.groups]))
        self.base = np.column_stack(nuisance)
        bw = self.w[:, None]*self.base
        self.proj = np.eye(len(y))-bw @ np.linalg.pinv(bw)
        trial = np.minimum(self.x[:, None], np.r_[1., CAPS])
        z = self.proj @ (self.w[:, None]*trial)
        norm = np.linalg.norm(z, axis=0)
        self.block = z/norm
        self.weights = self.w[:, None]*self.block
        self.strength = norm
        self.counts = np.array([len(np.unique(self.groups[self.x > c])) for c in CAPS])
        self.support = np.array([np.any((self.x > c) & increasing) and
                                 np.any((self.x > c) & ~increasing) for c in CAPS])
        self.support &= self.counts >= 3
        self.mean, self.ordinary = self.fit(self.x)
        self.resid = y-self.mean

    def fit(self, x, y=None):
        observed = self.y if y is None else y
        mat = np.column_stack([self.base, x])
        coef = np.linalg.lstsq(mat*self.w[:, None], observed*self.w, rcond=None)[0]
        return mat @ coef, coef

    def gains(self, y):
        # Positive slope. Squared positive projection is the fit improvement
        # over the baseline alone for each preselected shape.
        projection = np.maximum(0., self.weights.T @ y)
        return projection[1:]**2-projection[0]**2

    def null(self, seed=None):
        if seed is None:
            seed = 724 if self.band == 'diam' else 725
        flips = signs(len(self.nights), TEST, seed)
        data = self.mean[:, None]+self.resid[:, None]*flips[self.groups]
        return self.gains(data)

    def evaluate(self, selected=None):
        observed = self.gains(self.y)
        null = self.null()
        if selected is None:
            selected = int(np.argmax(np.where(self.support, observed, -np.inf)))
            control = np.max(null[self.support], axis=0)
        else:
            control = null[selected]
        rank = ranks(control, observed[selected])
        rows = []
        for j, q in enumerate(CAPS):
            fitted, coeff = self.fit(np.minimum(self.x, q))
            pos = min(self.ordinary[-1], coeff[-1]) > 0
            limit = .01 if self.band == 'diam' else .05
            keep = bool(self.support[j] and j == selected and pos and observed[j] > 0 and rank <= limit)
            rows.append(dict(band=self.band, q=q, n=len(self.t), nights=len(self.nights),
                    above=self.counts[j], supported=self.support[j], selected=selected == j,
                    base=self.ordinary[0], gradient=self.ordinary[-1], clipped_slope=coeff[-1],
                    rss=np.sum((self.w*self.resid)**2), clipped_rss=np.sum((self.w*(self.y-fitted))**2),
                    gain=observed[j], rank=rank if selected == j else np.nan, passed=keep))
        return pd.DataFrame(rows)


def main(blue=False):
    spectra = model()
    coef = pd.read_csv(ROOT/'coefficients.csv')
    for key in ['vrad', 'teff']:
        np.testing.assert_allclose(getattr(spectra, key), coef.query('series==@key').value, rtol=1e-8)
    band = 'k' if blue else 'diam'
    test = Scan(band, spectra)
    if blue:
        original = pd.read_csv(ROOT/'diam.csv')
        j = int(original.index[original.selected][0])
        outcome = test.evaluate(j)
    else:
        outcome = test.evaluate()
    print(outcome.round(6).to_string(index=False))
    outcome.to_csv(ROOT/f'{band}.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main('--photometry' in sys.argv)
