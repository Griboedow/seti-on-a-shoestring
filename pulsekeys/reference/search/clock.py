"""Search for a common symbol boundary in pairs of off-pulse contrasts."""

import numpy as np


def blocks(signal):
    """Use all complete 128-rotation segments and center each one separately."""
    n = len(signal) // 128
    x = np.asarray(signal[: 128 * n], float).reshape(n, 128)
    x = x - np.median(x, axis=1, keepdims=True)
    scale = 1.4826 * np.median(abs(x), axis=1, keepdims=True)
    return np.divide(x, scale, out=np.zeros_like(x), where=scale > 0).clip(-2.5, 2.5)


def evidence(signal, pattern, lag=1):
    """One score for each segment, word phase and doublet start modulo four."""
    d = blocks(signal)
    z = (d[:, :124] * d[:, lag : 124 + lag]).reshape(len(d), 31, 4)
    words = np.lib.stride_tricks.sliding_window_view(z, 8, axis=1)
    # Three words for each of the 8 candidate boundaries, without wrapping.
    words = words.reshape(len(d), 3, 8, 4, 8)
    # The algebraic shift removes roundoff for three identical floats.
    delta = words - words[:, :1]
    dev = delta - delta.mean(axis=1, keepdims=True)
    mass = (dev * dev).sum(axis=(1, 4))
    cross = ((dev * pattern).sum(-1) ** 2).sum(1) - mass
    centered = cross - cross.mean(axis=1, keepdims=True)
    # Each time segment has a common scale across all phases and lanes.
    energy = mass.sum(axis=(1, 2), keepdims=True)
    return np.divide(centered, energy, out=np.zeros_like(centered), where=energy > 0)


def standardize(e):
    rms = np.sqrt((e**2).sum(axis=0).mean(axis=0))
    return np.divide(e, rms, out=np.zeros_like(e), where=rms > 0)


def draws(e, shifts):
    """Rotate all four lanes together and refit the best phase on every draw."""
    n = len(shifts)
    total = np.zeros((n, 8, 4))
    for j in range(len(e)):
        lookup = e[j][(np.arange(8)[:, None] + np.arange(8)) % 8]
        total += lookup[shifts[:, j]]
    return total.reshape(n, 32).max(axis=1)


def inject(base, amplitude, offset, keys, bits, pattern):
    """Add the reference and the matching signed copy in units of gate difference."""
    out = base.copy()
    pos = offset + 4 * np.arange(len(keys))
    out[pos] += amplitude * keys
    out[pos + 1] += amplitude * keys * np.repeat(bits, 8) * np.tile(pattern, len(bits))
    return out
