"""Independent time-domain and phase-randomization audits of the reference code."""

from itertools import combinations

import numpy as np

# Enumerate the actual starts within a segment, without sliding or wrapping words.
_STARTS = np.array(
    [[[p + 32 * b + 4 * j for j in range(8)] for b in range(3)] for p in range(32)]
)
_CHIPS = np.array([(-1) ** j.bit_count() for j in range(8)])


def direct(signal, lag=1):
    """Return standardized scores indexed by segment, word phase and start lane."""
    if lag not in (1, 2):
        raise ValueError("Only the primary lag and the lag-two control are defined")
    n = len(signal) // 128
    x = np.asarray(signal, dtype=np.float64)[: 128 * n].reshape(n, 128)
    centered = x - np.median(x, axis=1)[:, None]
    scale = 1.4826 * np.median(np.abs(centered), axis=1)
    valid = scale > 0
    d = np.zeros_like(centered)
    d[valid] = np.clip(centered[valid] / scale[valid, None], -2.5, 2.5)

    # Axes are segment, offset, word, doublet. Each unordered pair occurs twice.
    z = d[:, _STARTS] * d[:, _STARTS + lag]
    # Averaging three identical floats may leave roundoff that would be
    # amplified by the two normalizations below. Such triples have zero spread.
    fixed = (z[:, :, 0] == z[:, :, 1]) & (z[:, :, 1] == z[:, :, 2])
    z -= z.mean(axis=2, keepdims=True)
    np.copyto(z, 0.0, where=fixed[:, :, None, :])
    total_energy = (z * z).sum(axis=(1, 2, 3))
    signed = z * _CHIPS
    cross = np.zeros((n, 32, 3))
    for j, k in combinations(range(8), 2):
        cross += signed[..., j] * signed[..., k]
    table = (2 * cross.sum(axis=2)).reshape(n, 8, 4)
    table -= table.mean(axis=1, keepdims=True)
    valid = total_energy > 0
    table[valid] /= total_energy[valid, None, None]
    table[~valid] = 0

    norm = np.linalg.norm(table.reshape(n * 8, 4), axis=0) / np.sqrt(8)
    valid = norm > 0
    table[:, :, valid] /= norm[valid]
    table[:, :, ~valid] = 0
    return table


def check_randomizations(e, shifts, scores):
    """Rebuild the maximum for every supplied shift vector by rotating full tables."""
    e = np.asarray(e, dtype=np.float64)
    shifts = np.asarray(shifts)
    scores = np.asarray(scores)
    assert e.shape == (len(e), 8, 4)
    assert shifts.shape == (len(scores), len(e)) and scores.ndim == 1
    assert np.issubdtype(shifts.dtype, np.integer)
    assert np.all((0 <= shifts) & (shifts < 8))

    # Sum small groups of segments first. Each table has at most 8**3 rows,
    # indexed by the base-eight digits of the supplied rotations.
    rotated = np.stack([np.roll(e, -r, axis=1) for r in range(8)], axis=1)
    rotated = rotated.reshape(len(e), 8, 32)
    tables = []
    for start in range(0, len(e), 3):
        table = rotated[start]
        index = shifts[:, start].astype(np.intp)
        for j in range(start + 1, min(start + 3, len(e))):
            table = (table[:, None, :] + rotated[j]).reshape(-1, 32)
            index *= 8
            index += shifts[:, j]
        tables.append((table, index))

    rebuilt = np.empty(len(scores))
    for start in range(0, len(scores), 2048):
        batch = slice(start, start + 2048)
        total = np.zeros((len(shifts[batch]), 32))
        for table, index in tables:
            total += table[index[batch]]
        rebuilt[batch] = total.max(axis=1)
    np.testing.assert_allclose(scores, rebuilt, rtol=0, atol=1e-12)
