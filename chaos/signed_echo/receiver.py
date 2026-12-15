"""Signed lag-axis search. Each record is (polarization, recorder block, time)."""
import numpy as np
from data import DT, LENGTH

DELAYS = np.arange(4, 33)
WIDTHS = (16, 32, 64)
POLS = (0, 1, 2)   # 2 means sum the two products before normalizing


def axis(c):
    z = c-c.mean()
    square = np.mean(z*z)
    phi = np.angle(square)/2
    r = np.real(z*np.exp(-1j*phi))
    power = np.mean(abs(z)**2)
    rms = np.sqrt(np.mean(r*r))
    return dict(n=c.size, R=float(abs(square)/max(power, 1e-30)), phase=float(phi),
                mean_abs=float(abs(c.mean())), rms=float(rms),
                kurtosis=float(np.mean(r**4)/max(rms**4, 1e-30)),
                positive=float((r > 0).mean()),
                change=float(np.mean(np.diff(r > 0, axis=-1))))


def series(x, d, width, pol, origin):
    """Direct, non-padded implementation, also used to check discovery prefix sums."""
    start = origin+max(0, (d-origin+width-1)//width)*width
    stop = start+((x.shape[-1]-start)//width)*width
    x = x.astype(complex)
    if pol != 2:
        x = x[pol:pol+1]
    def split(t):
        return t.reshape(*t.shape[:-1], -1, width)
    y = split(x[..., start:stop])
    z = split(x[..., start-d:stop-d])
    def add(t):
        return t.sum(axis=(0, -1))
    return add(y*z.conj())/np.sqrt(np.maximum(add(abs(y)**2)*add(abs(z)**2), 1e-30))


def prefix(x):
    return np.pad(np.cumsum(x, axis=-1), ((0, 0), (0, 0), (0, 0), (1, 0)))


def scan(batch, fixed=None):
    """Return one row per trial. Each trial searches lag, width, feed and offset."""
    x = np.asarray(batch, dtype=complex)
    assert x.ndim == 4 and x.shape[1] == 2 and x.shape[-1] == LENGTH
    if fixed is None:
        delays, widths, pols = DELAYS, WIDTHS, POLS
    else:
        d, w, p = fixed
        delays, widths, pols = [d], [w], [p]
    if len(pols) == 1 and pols[0] != 2:
        x = x[:, pols[0]:pols[0]+1]
    def project(z):
        if len(pols) > 1:
            return np.concatenate([z, z.sum(axis=1, keepdims=True)], axis=1)
        return z.sum(axis=1, keepdims=True)
    power = prefix(project(abs(x)**2))
    peak = np.full(len(x), -np.inf)
    params = np.zeros((len(x), 4), dtype=int)
    for d in delays:
        corr = prefix(project(x[..., d:]*x[..., :-d].conj()))
        for w in widths:
            stride = w//8
            start = np.arange(0, LENGTH-w+1, stride)
            # Omit pairs crossing a packet boundary. Padding contributes neither a
            # product nor a sample to the centering and normalization denominators.
            valid = start >= d
            i = np.maximum(start, d)
            numer = corr[..., i+w-d]-corr[..., i-d]
            direct = power[..., i+w]-power[..., i]
            delayed = power[..., i+w-d]-power[..., i-d]
            c = numer/np.sqrt(np.maximum(direct*delayed, 1e-30))
            c[..., ~valid] = 0
            c = np.pad(c, ((0, 0), (0, 0), (0, 0), (0, 7))).reshape(len(x), len(pols), -1, 8)
            n = x.shape[2]*np.bincount((start[valid]//stride) % 8, minlength=8)
            avg = c.sum(axis=2)/n
            variance = (abs(c)**2).sum(axis=2)/n-abs(avg)**2
            pseudo = (c*c).sum(axis=2)/n-avg*avg
            score = abs(pseudo)/np.maximum(variance, 1e-20)
            best = score.reshape(len(x), -1).argmax(axis=1)
            pol, offset = np.divmod(best, 8)
            value = score[np.arange(len(x)), pol, offset]
            better = value > peak
            params[better, 0] = d
            params[better, 1] = w
            params[better, 2] = np.asarray(pols)[pol[better]]
            params[better, 3] = offset[better]*stride
            peak[better] = value[better]
    return params, peak


def decision(result):
    return bool(result["R"] >= .25 and result["kurtosis"] <= 2.55 and
                .20 <= result["positive"] <= .80 and .15 <= result["change"] <= .85)


def measure(x, fixed=None):
    params, r = scan(x[None], fixed)
    d, w, pol, origin = map(int, params[0])
    stats = axis(series(x, d, w, pol, origin))
    np.testing.assert_allclose(r[0], stats["R"], rtol=2e-7, atol=1e-8)
    return dict(delay=d, width=w, pol=pol, origin=origin, lag_ms=d*DT*1e3,
                duration_ms=w*DT*1e3, **stats, shape=decision(stats))


def randomized(x, count, rng):
    """Unitary and identical at each Fourier bin for both polarization channels."""
    phase = rng.uniform(-np.pi, np.pi, (count, 1, *x.shape[1:]))
    return np.fft.ifft(np.fft.fft(x.astype(complex))[None]*np.exp(1j*phase))
