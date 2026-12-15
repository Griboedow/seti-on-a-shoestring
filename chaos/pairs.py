"""A periodic change in lagged power covariance for a changing reference."""
from functools import lru_cache
import warnings

import numpy as np

LAGS = (8, 16, 32, 64)
NT = 2048
MODES = ("strict", "quantized")


def normalize(x):
    centered = x - x.mean(axis=-1, keepdims=True)
    rms = np.sqrt(np.mean(centered**2, axis=-1, keepdims=True))
    return centered / np.where(rms > 0, rms, np.nan)


def envelopes(power):
    """Return mode -> (window x tile x time, number of usable channels)."""
    if power.shape != (4, NT, 512):
        raise ValueError(power.shape)
    x = np.ascontiguousarray(power.transpose(0, 2, 1), dtype=np.float32)
    ok = np.isfinite(x).all(-1) & (x.min(-1) >= 0)
    ok &= ((x == 0) | (x == 255)).mean(-1) < 0.05
    x -= np.median(x, axis=-1, keepdims=True)
    mad = np.median(np.abs(x), axis=-1)
    sigma = x.std(-1)
    masks = [(ok & (mad > 0), 1.4826 * mad),
             (ok & ((x != 0).mean(-1) >= 0.05) & (sigma > 0), sigma)]
    out = {}
    for mode, (keep, scale) in zip(MODES, masks):
        weights = np.divide(1., scale, out=np.zeros_like(scale), where=keep)
        z = np.where(keep[..., None], x * weights[..., None], 0.)
        n = keep.reshape(4, 32, 16).sum(-1)
        total = np.clip(z, -5, 5).reshape(4, 32, 16, NT).sum(2)
        avg = total / np.where(n[..., None] >= 12, n[..., None], np.nan)
        out[mode] = (normalize(avg), n)
    return out


@lru_cache
def harmonic(lag):
    return np.exp(-1j*np.pi*np.arange(NT - 2*lag)/lag)


def scores(x):
    """Time is the last dimension. The output ends with the lag dimension."""
    out = []
    for lag in LAGS:
        n = NT - 2*lag
        base = x[..., :n]
        def ac(d):
            return base * x[..., d:d+n]

        def cyclic(p):
            return np.abs(np.einsum("...t,t->...", p, harmonic(lag))) / n

        primary = ac(lag)
        alt = cyclic(primary) - (cyclic(ac(lag-1)) + cyclic(ac(lag+1))) / 2
        match = primary.mean(-1) - np.maximum(0, ac(2*lag).mean(-1))
        out.append(np.minimum(alt, match))
    return np.stack(out, axis=-1)


def scan_scores(windows):
    """Windows must be the first axis."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        med = np.nanmedian(windows, axis=0)
    return np.where(np.isfinite(windows).sum(axis=0) >= 3, med, np.nan)


def statistics(pairs):
    """Shape (pairs, target/control, tiles, lags). All pairs must exist."""
    on, off = pairs[:, 0], pairs[:, 1]
    valid = np.isfinite(pairs).all(axis=(0, 1))
    return valid, np.median(on - off, axis=0), np.median(on, axis=0), np.median(off, axis=0)


def choose(pairs):
    valid, diff, _, _ = statistics(pairs)
    if not valid.any():
        return None
    return tuple(map(int, np.unravel_index(np.argmax(np.where(valid, diff, -np.inf)), valid.shape)))


def validate(pairs, cell):
    valid, diff, on, off = statistics(pairs)
    row = dict(eligible=int(valid.sum()), pairs=len(pairs), support="", target_score="",
               comparison_score="", difference="", target_rank="", contrast_rank="",
               comparison_rank="", outcome="no forecast")
    if cell is None:
        return row
    if not valid[cell]:
        row["outcome"] = "missing cell"
        return row

    def rank(data):
        return int((data[valid] >= data[cell]).sum())

    target, contrast, control = rank(on), rank(diff), rank(off)
    a = pairs[:, :, cell[0], cell[1]]
    support = int((a[:, 0] > a[:, 1]).sum())
    passed = (on[cell] > 0 and support >= .75 * len(pairs)
              and target == contrast == 1 and control > 5)
    row.update(support=support, target_score=on[cell], comparison_score=off[cell],
               difference=diff[cell], target_rank=target, contrast_rank=contrast,
               comparison_rank=control, outcome="coverage" if valid.sum() < 120 else
               ("pass" if passed else "failed"))
    return row
