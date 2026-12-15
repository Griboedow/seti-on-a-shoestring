"""Two held-out response tests with exact cyclic ranks from short-lag correlations."""

from dataclasses import dataclass

import numpy as np
from scipy.fft import irfft, rfft

METHODS = {"replication": (4, 0.0125, 20261215), "pairs": (3, 0.00625, 20261216)}


def robust(x):
    center = np.median(x)
    return center, 1.4826 * np.median(abs(x - center))


def directions(e):
    return np.sign(e[..., 1] - e[..., 0]) * np.sign(e[..., 3] - e[..., 2])


def aligned(e, phase):
    end = phase + 32 * (len(e) // 32 - 1)
    groups = e[phase:end].reshape(-1, 8, 4)
    return np.arange(phase + 3, end, 4).reshape(-1, 8), directions(groups)


def score(y, method):
    """The training objective, vectorized over possible frame starts."""
    if method == "replication":
        a, b = y[..., ::2].sum(-1), y[..., 1::2].sum(-1)
        num = (a * b).sum(-1)
        den = np.sqrt((a * a).sum(-1) * (b * b).sum(-1))
    else:
        energy = (y * y).sum(axis=(-1, -2))
        num = (y.sum(-1) ** 2).sum(-1) - energy
        den = 7 * energy
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def training(e, d, method):
    n = 32 * (len(e) // 32 - 1)
    # The first 32 views have equal exposure and differ only in phase.
    shape = (32, -1, 8, 4)
    v = np.lib.stride_tricks.sliding_window_view(e, n)[:32].reshape(shape)
    r = np.lib.stride_tricks.sliding_window_view(d, n)[:32].reshape(shape)
    return score(directions(v) * r[..., 3], method)


def all_shifts(d, idx, key, method):
    """Compute every displacement with circular correlations, using O(N) space.

    At quartet lag j the product of responses at t+s and t+s+4j is cyclic
    in the shift s. Cross-correlate this series with the unshifted key
    products, leaving zeros at unused rotations and across frame boundaries.
    Even lags also supply the two norms for the original cosine.
    """
    n = len(d)
    old = method == "replication"
    kernels = np.zeros((3 if old else 2, n // 2 + 1), dtype=complex)
    lags = np.arange(8)[:, None] * 4
    products = d * d[(np.arange(n) + lags) % n]
    spectra = rfft(products, axis=1)
    weights = np.zeros((12 if old else 8, n))
    jobs = []
    for j in range(8):
        if not old or j % 2:
            jobs.append((j, 0 if j else 1, slice(None)))
        else:
            jobs.extend([(j, 1, slice(0, None, 2)), (j, 2, slice(1, None, 2))])
    for i, (j, _, cols) in enumerate(jobs):
        a = key[:, : 8 - j][:, cols]
        b = key[:, j:][:, cols]
        positions = idx[:, : 8 - j][:, cols]
        weights[i, positions] = a * b
    key_spectra = rfft(weights, axis=1).conj()
    for i, (j, dst, _) in enumerate(jobs):
        factor = 2 if old and dst and j else 1
        kernels[dst] += factor * key_spectra[i] * spectra[j]
    values = irfft(kernels, n=n, axis=1)
    if old:
        num = values[0]
        den = np.sqrt(np.maximum(values[1], 0) * np.maximum(values[2], 0))
    else:
        num, den = 2 * values[0], 7 * values[1]
    result = np.divide(num, den, out=np.zeros(n), where=den > 0)
    # Repair singular FFT denominators with the direct definition.
    small = np.flatnonzero(den <= max(1e-14, den.max() * 1e-12))
    if len(small) and np.any(key) and np.any(d):
        for start in range(0, len(small), 64):
            shifts = small[start : start + 64]
            y = d[(idx + shifts[:, None, None]) % n] * key
            result[shifts] = score(y, method)
    return result


def upper(x, y):
    """Inclusive rank among H squared pairs, in O(H log H) time."""
    threshold = x[0] + y[0] - 2e-12
    return float(
        (len(y) - np.searchsorted(np.sort(y), threshold - x)).sum() / (len(x) * len(y))
    )


def normalized(x, y):
    norm = np.sqrt(x.var() + y.var())
    if norm < 1e-14:
        return np.zeros_like(x), np.zeros_like(y)
    return (x - x.mean()) / norm, (y - y.mean()) / norm


@dataclass
class Result:
    row: dict
    shifts: tuple


def evaluate(e, raw, method, diagnostics=False):
    sections = METHODS[method][0]
    h = len(e) // (32 * sections) * 32
    train_end = (sections - 2) * h
    assert h >= 128 and len(e) == len(raw)
    center, scale = robust(raw[:train_end])
    if scale <= 0:
        raise ValueError("zero_training_MAD")
    d = (raw - center) / scale
    clipped = d.clip(-4, 4)
    fits = training(e[:train_end], clipped[:train_end], method)
    phase = int(fits.argmax())
    shifts, clean = [], []
    extreme = matches = 0
    for start in (train_end, train_end + h):
        sec = slice(start, start + h)
        idx, key = aligned(e[sec], phase)
        shifts.append(all_shifts(clipped[sec], idx, key, method))
        if diagnostics:
            y = clipped[sec][idx] * key
            matches += int(np.sum(y[:, ::2].sum(-1) * y[:, 1::2].sum(-1) > 0))
            outlier = abs(d[sec]) > 4
            extreme += int(outlier.sum())
            clean.append(all_shifts(np.where(outlier, 0, d[sec]), idx, key, method))
    x, y = shifts
    u, v = normalized(x, y)
    row = {
        "phase": phase,
        "first": float(x[0]),
        "second": float(y[0]),
        "fit": float(fits[phase]),
        "used": sections * h,
        "shift_p": upper(x, y),
        "z": float(u[0] + v[0]),
        "earlier_z": float(u[-1] + v[-1]),
        "noise_scale": float(scale),
    }
    if diagnostics:
        a, b = normalized(*clean)
        row.update(
            shift_pairs=h * h,
            validation_blocks=2 * (h // 32 - 1),
            matches=matches,
            extreme=extreme,
            masked_p=upper(*clean),
            masked_z=float(a[0] + b[0]),
        )
    return Result(row, (u, v))
