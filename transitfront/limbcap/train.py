"""Estimate displacement from spectroscopy. Save model coefficients before diameter tests."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from archive import ROOT, read

SPLINE = (48304.7362421, 5.36627863, -.0851)
FOURIER = (48304.732663390016, 5.36627561, -.0600)
PHASE = np.arange(8192)/8192
FMT = '%.12g'


def phase(t, clock=SPLINE):
    ref, period, change = clock
    dt = t-ref
    return (dt/(period+change*dt/(86400*365.25))) % 1


def observe(label):
    rows = []
    for r in read():
        source = r[1].split(';')[0]
        if label == 'k':
            use = source == 'mag' and r[2] == 'K_CTIO_ANDICAM'
        else:
            use = source == label
        if use:
            rows.append([r[0], r[-2], r[-1], r[2][1] if label == 'diam' else 0.])
    d = np.asarray(rows, float)
    keep = (d[:, 2] > 0) & np.all(np.isfinite(d), axis=1)
    d = d[keep]
    d[:, 2] = np.maximum(d[:, 2], .5*np.median(d[:, 2]))
    return d.T


def basis(phi, order):
    angle = 2*np.pi*phi[:, None]*np.arange(1, order+1)
    return np.column_stack([np.ones(len(phi)), np.cos(angle), np.sin(angle)])


def integrate(coef):
    """Integral of negative velocity apart from the constant period/(2*pi)."""
    cosine, sine = np.split(coef[1:], 2)
    n = np.arange(1, len(cosine)+1)
    return np.r_[0., sine/n, -cosine/n]


@dataclass
class Spectra:
    vrad: np.ndarray
    teff: np.ndarray
    clock: tuple = SPLINE

    def raw(self, p):
        return basis(p, len(self.vrad)//2) @ integrate(self.vrad)

    def displacement(self, p):
        fixed = self.raw(PHASE)
        return (self.raw(p)-fixed.min())/np.ptp(fixed)

    def temperature(self, p):
        return basis(p, len(self.teff)//2) @ self.teff

    def velocity(self, p):
        return basis(p, len(self.vrad)//2) @ self.vrad


def fit(rows, order, clock=SPLINE, skip=None):
    t, y, err, _ = rows
    use = np.ones_like(t, bool) if skip is None else np.floor(t) != skip
    b = basis(phase(t[use], clock), order)
    x = b/err[use, None]
    params = np.linalg.lstsq(x, y[use]/err[use], rcond=None)[0]
    return params, np.linalg.cond(x), np.std(y[use]-b @ params)


def model(rv=6, temperature=3, clock=SPLINE):
    v = fit(observe('vrad'), rv, clock)[0]
    t = fit(observe('teff'), temperature, clock)[0]
    return Spectra(v, t, clock)


def main():
    coef, stats = [], []
    for label, order in [('vrad', 6), ('teff', 3)]:
        obs = observe(label)
        dates = np.unique(np.floor(obs[0]))
        params, condition, rms = fit(obs, order)
        print(label, len(obs[0]), len(dates), 'condition', condition, 'rms', rms)
        print('Time', obs[0].min(), obs[0].max(), 'errors', np.percentile(obs[2], [0, 50, 100]))
        for i, val in enumerate(params):
            coef.append(dict(series=label, index=i, value=val))
        main = model()
        p = PHASE[::16]
        for date in dates:
            fit_new, cond, _ = fit(obs, order, skip=date)
            if label == 'vrad':
                changed = Spectra(fit_new, main.teff)
                delta = changed.displacement(p)-main.displacement(p)
            else:
                changed = Spectra(main.vrad, fit_new)
                delta = changed.temperature(p)-main.temperature(p)
            stats.append(dict(series=label, skip=date, condition=cond, rms_change=np.std(delta),
                              max_abs_change=np.max(abs(delta))))
    tbl = pd.DataFrame(coef)
    print(tbl.round(4).to_string(index=False))
    tbl.to_csv(ROOT/'coefficients.csv', index=False, float_format=FMT)
    check = pd.DataFrame(stats)
    check.to_csv(ROOT/'leave_one.csv', index=False, float_format=FMT)
    print(check.groupby('series').max())
    pred = pd.DataFrame(dict(phase=p, velocity=main.velocity(p), x=main.displacement(p),
                             temperature=main.temperature(p)))
    print(pred.agg(['min', 'max']))
    pred.to_csv(ROOT/'prediction.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
