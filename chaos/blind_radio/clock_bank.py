"""Cyclic lag-product search for a dense set of fractional half-durations."""
from functools import lru_cache
import warnings

import numpy as np

N = 1920
H = np.unique(np.r_[np.arange(24, 257) / 4, (2 * N) / np.arange(60, 641)])
# N/(2h) ranges from 15 to 160 cycles over the common time support.
TILES = 63
MIN_TILES = 48


@lru_cache(maxsize=1)
def kernels():
    """Group all required complex demodulations by integer sample delay."""
    out = []
    phase = (np.pi / H)[:, None] * np.arange(N)
    phasors = np.exp(-1j * phase)
    phasors -= phasors.mean(axis=1, keepdims=True)
    phasors /= N
    for lag in range(4, 67):
        trial, offset = np.where(np.abs(H[:, None] + [-2, 0, 2] - lag) < 1)
        weight = 1 - np.abs(H[trial] + 2 * (offset - 1) - lag)
        k = phasors[trial] * weight[:, None]
        # Two real matrix products packed into one dense multiply.
        matrix = np.ascontiguousarray(np.r_[k.real, k.imag].T, dtype=np.float32)
        out.append((lag, matrix, trial, offset))
    return out


def interpolate(a, d):
    lo = np.floor(d).astype(int)
    hi = np.ceil(d).astype(int)
    return a[:, lo] + (a[:, hi] - a[:, lo]) * (d - lo).astype(np.float32)


def window_scores(x):
    """Input shape (..., 2048). No padding or interpolation across windows."""
    if x.shape[-1] != 2048:
        raise ValueError("Expected 2048 samples")
    flat = np.asarray(x, dtype=np.float32).reshape(-1, 2048)
    p = flat[:, :N]
    means = np.empty((len(flat), 129), dtype=np.float32)
    real = np.zeros((len(flat), len(H), 3), dtype=np.float32)
    imag = np.zeros_like(real)
    for lag, matrix, trial, offset in kernels():
        product = p * flat[:, lag:lag+N]
        means[:, lag] = product.mean(axis=1)
        z = product @ matrix
        real[:, trial, offset] += z[:, :len(trial)]
        imag[:, trial, offset] += z[:, len(trial):]
    for lag in range(67, 129):
        means[:, lag] = np.einsum("nt,nt->n", p, flat[:, lag:lag+N]) / N
    c = np.hypot(real, imag)
    alt = c[:, :, 1] - (c[:, :, 0] + c[:, :, 2]) * .5
    copy = interpolate(means, H) - np.maximum(0, interpolate(means, 2 * H))
    return np.minimum(alt, copy).reshape(*x.shape[:-1], len(H))


def scores(x):
    """For (..., four windows, time), return (..., clocks)."""
    w = window_scores(x)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        med = np.nanmedian(w, axis=-2)
    return np.where(np.isfinite(w).sum(axis=-2) >= 3, med, np.nan)


def pooled(scans, swap=0):
    """The same swaps are used in training and validation for a given star."""
    sign = np.arange(3) * 2 + ((swap >> np.arange(3)) & 1)
    on, off = scans[sign], scans[sign ^ 1]
    valid = np.isfinite(scans).all(axis=(0, 2))
    t, b, d = (np.median(x, axis=0) for x in (on, off, on - off))
    return valid, t, b, d, on, off


def choose(pool):
    valid, t, _, d, *_ = pool
    if not valid.any():
        return None
    q = np.where(valid[:, None], np.minimum(t, d), -np.inf)
    return tuple(map(int, np.unravel_index(q.argmax(), q.shape)))


def judge(pool, cell, train_tiles):
    valid, t, b, d, on, off = pool
    tiles = int(valid.sum())
    size = int(tiles * len(H))
    row = dict(tiles=tiles, cells=size, positive_wins="", t="", b="", d="",
               rank_t="", rank_b="", rank_d="", quality="", outcome="unavailable")
    if cell is None or not valid[cell[0]] or min(tiles, train_tiles) < MIN_TILES:
        return row
    target, control = on[:, *cell], off[:, *cell]
    wins = int(((target > 0) & (target > control)).sum())
    rt, rb, rd = (int((a[valid] >= a[cell]).sum()) for a in (t, b, d))
    passed = wins == 3 and max(rt, rd) * 160 <= size and rb * 20 > size
    row.update(positive_wins=wins, t=float(t[cell]), b=float(b[cell]), d=float(d[cell]),
               rank_t=rt, rank_b=rb, rank_d=rd, quality=float(min(t[cell], d[cell])),
               outcome="pass" if passed else "failed")
    return row
