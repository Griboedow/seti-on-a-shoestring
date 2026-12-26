"""Fit clocks on even nominal cycles and test a narrow central peak on odd cycles."""
import sys

from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
import numpy as np
import pandas as pd

from get import ROOT, SCR

BINS = 256
WIDTH = np.arange(24, 65, 4)
FREQ_STEPS = np.linspace(-.00015, .00015, 121)


def correction(mjd, ra, dec):
    grid = np.arange(np.floor(min(mjd)), np.ceil(max(mjd))+1)
    earth = get_body_barycentric('earth', Time(grid, format='mjd', scale='tt')).xyz.to_value('au')
    ra, dec = np.deg2rad([ra, dec])
    vector = np.array([np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)])
    return np.interp(mjd, grid, vector @ earth * 499.00478384/86400.)


def read(row, path, soft):
    with fits.open(SCR / path, memmap=False) as ff:
        h, d = ff[1].header, ff[1].data
        assert abs(h['RA_OBJ']-row.ra) <= .001 and abs(h['DEC_OBJ']-row.dec) <= .001
        if soft:
            assert np.all(d['BAND'] == 'SUM') and np.all(d['BARYCENTER'] == 'F')
            assert np.max(abs(.5*(d['T_START_OBS']+d['T_STOP_OBS'])-d['TIME'])) < 1e-8
        t = d['TIME'].astype(float)
        dt = d['TIMEDEL'].astype(float)
        y, e = d['RATE'].astype(float), d['ERROR'].astype(float)
        ref = h.get('MJDREF', h.get('MJDREFI', 0.) + h.get('MJDREFF', 0.))
        unit = h['TIMEUNIT'].strip().lower()
        assert unit in ('d', 's')
        t = ref + (t+h.get('TIMEZERO', 0.))/(86400. if unit == 's' else 1.)
        ok = np.isfinite(t+y+e+dt) & (e > 0)
        if soft:
            ok &= (dt >= 30) & (d['RDCHI_SQ'] >= 0) & (d['RDCHI_SQ'] <= 2)
        else:
            ok &= (d['DATA_FLAG'] == 0) & (d['PCODEFR'] >= .1) & (dt >= 64) & (dt <= 1800)
        t += (.5-h.get('TIMEPIXR', .5))*dt/86400
        ok &= (t < 56000) if soft else (t >= 56000)
        t, dt, y, e = t[ok], dt[ok]/86400, y[ok], e[ok]
        if h.get('TIMEREF', '').strip().upper() not in ('SOLARSYSTEM', 'BARYCENTER'):
            t += correction(t, row.ra, row.dec)
    return t, dt, y, e


def box(t, y, w, period):
    best = None
    ref = np.median(t)
    start = np.arange(BINS)
    end = start[None, :] + WIDTH[:, None]
    for offset in FREQ_STEPS:
        p = period * (1 + offset)
        index = (((t-ref)/p % 1)*BINS).astype(int) % BINS
        weights = np.bincount(index, w, minlength=BINS)
        flux = np.bincount(index, y*w, minlength=BINS)
        ww = np.r_[0., np.tile(weights, 2).cumsum()]
        yy = np.r_[0., np.tile(flux, 2).cumsum()]
        a = ww[end]-ww[start]
        b = w.sum()-a
        z = yy[end]-yy[start]
        with np.errstate(divide='ignore', invalid='ignore'):
            contrast = (flux.sum()-z)/b - z/a
            gain = contrast / np.sqrt(1/a+1/b)
        i, j = np.unravel_index(np.nanargmax(gain), gain.shape)
        if best is None or gain[i, j] > best['snr']:
            half = WIDTH[i]/2/BINS
            best = dict(snr=gain[i, j], t0=ref+p*(j/BINS+half), p=p,
                        half=half, calibration_depth=contrast[i, j])
    return best


def jackknife(y, w, masks, group):
    """Four weighted means and the covariance of linear contrasts."""
    use = np.any(masks, axis=0)
    _, k = np.unique(group[use], return_inverse=True)
    total = np.array([np.bincount(k, (w*x)[use]) for x in masks])
    signal = np.array([np.bincount(k, (w*y*x)[use]) for x in masks])
    n = total.shape[1]
    if n < 15 or np.max(total/total.sum(axis=1, keepdims=True)) >= 1:
        return
    contrasts = np.array([[1., -.5, -.5, 0.], [0., -.5, -.5, 1.]])
    mean = signal.sum(axis=1) / total.sum(axis=1)
    estimates = contrasts @ mean
    loo = contrasts @ ((signal.sum(axis=1, keepdims=True)-signal) /
                       (total.sum(axis=1, keepdims=True)-total))
    errors = np.sqrt(n-1) * loo.std(axis=1)
    return n, mean, estimates, errors


def measure(row, path, soft):
    t, dt, rate, error = read(row, path, soft)
    cal = np.floor((t-50000)/row.period).astype(int) % 2 == 0
    med = np.median(rate[cal])
    scatter = 1.4826*np.median(abs(rate[cal]-med))

    def clip(x):
        return np.clip(x, med-6*scatter, med+6*scatter)

    weight = 1/np.maximum(np.median(error[cal]), error)**2
    fit = box(t[cal], clip(rate[cal]), weight[cal], row.period)
    p, zero, half = fit['p'], fit['t0'], fit['half']
    t, dt, rate, weight = [x[~cal] for x in (t, dt, rate, weight)]
    orbit = np.rint((t-zero)/p).astype(int)
    phase = ((t-zero)/p - orbit) / half
    width = dt/(2*p*half)
    rows = []
    for location, added, shift in [(0., 0., 0.), (-.4, 0., 0.), (.4, 0., 0.)] + [
            (0., level, lag) for level in (.05, .1, .25) for lag in (0., .1)]:
        rel = phase-location
        region = [abs(rel)+width < .18, (rel-width >= -.65) & (rel+width <= -.30),
                  (rel-width >= .30) & (rel+width <= .65),
                  (abs(phase)-width >= 1.4) & (abs(phase)+width <= 2.2)]
        counts = np.sum(region, axis=1)
        result = dict(name=row.name, location=location, injection=added, shift=shift,
                      test_n=len(t), center_n=counts[0], min_count=min(counts),
                      covered=False, eclipse=False, passed=False)
        if min(counts) >= 50:
            overlap = (np.minimum(phase+width, shift+.18) -
                       np.maximum(phase-width, shift-.18))
            y = clip(rate + added*fit['calibration_depth'] * np.clip(overlap/(2*width), 0., 1.))
            measured = jackknife(y, weight, region, orbit//20)
            if measured is not None:
                n, means, (excess, depth), (err, dep_err) = measured
                valid = depth > 5*dep_err
                result.update(covered=True, groups=n, center=means[0], left=means[1],
                              right=means[2], outside=means[3], excess=excess, error=err,
                              depth=depth, depth_error=dep_err, eclipse=valid,
                              passed=valid and excess >= 3*err and means[0] > max(means[1:3]))
        rows.append(result)
    return fit, rows


def run(soft):
    band = 'asm' if soft else 'bat'
    if soft:
        assert (ROOT/'bat.csv').exists()
    files = pd.read_csv(ROOT/f'{band}_files.csv').set_index('name')
    clocks, tests = [], []
    for r in pd.read_csv(ROOT/'targets.csv').itertuples():
        fit, result = measure(r, files.at[r.name, 'local'], soft)
        clocks.append(dict(name=r.name, **fit))
        tests += result
        print(r.name, fit, result[0], flush=True)
    pd.DataFrame(clocks).to_csv(ROOT/f'{band}_clocks.csv', index=False, float_format='%.13g')
    pd.DataFrame(tests).to_csv(ROOT/f'{band}.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    run('--asm' in sys.argv)
