"""Audit the two receivers from the four gate means, without the search implementation."""

from itertools import combinations

import numpy as np


def _scores(energy, response, phase, receiver, exhaustive=False):
    """Use consecutive slices and enumerate the 28 pairs of distinct quartets."""
    width = 32 * (len(energy) // 32 - 1)
    group = energy[phase : phase + width].reshape(-1, 4)
    first = np.sign(group[:, 1] - group[:, 0])
    last = np.sign(group[:, 3] - group[:, 2])

    if exhaustive:
        # Row k starts at rotation k, so the final row samples one rotation early.
        stream = np.concatenate((response, response[:-1]))
        views = np.lib.stride_tricks.sliding_window_view(stream, len(response))
    else:
        views = response[None, :]
    sampled = views[:, phase + 3 : phase + width : 4]
    y = (sampled * first * last).reshape(len(views), -1, 8)
    if receiver == "replication":
        odds = y[:, :, 0] + y[:, :, 2] + y[:, :, 4] + y[:, :, 6]
        evens = y[:, :, 1] + y[:, :, 3] + y[:, :, 5] + y[:, :, 7]
        num = (odds * evens).sum(axis=1)
        den = np.linalg.norm(odds, axis=1) * np.linalg.norm(evens, axis=1)
    else:
        num = np.zeros(len(views))
        for j, k in combinations(range(8), 2):
            num += (y[:, :, j] * y[:, :, k]).sum(axis=1)
        den = 3.5 * (y * y).sum(axis=(1, 2))
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def check(name, array, rows):
    """Rebuild both fits and validation scores, with exhaustive ranks for N <= 2560."""
    data = np.asarray(array, dtype=np.float64)
    assert data.ndim == 2 and data.shape[1] == 4 and np.isfinite(data).all(), name
    pulse, base, early, late = data.T
    energy = pulse - base
    difference = early - late
    exhaustive = len(data) <= 2560
    for receiver, parts in (("replication", 4), ("pairs", 3)):
        length = 32 * (len(data) // (32 * parts))
        used = length * parts
        split = used - 2 * length
        median = np.median(difference[:split])
        scale = 1.4826 * np.median(np.abs(difference[:split] - median))
        if scale == 0:
            assert receiver not in rows, (name, receiver, "zero training noise")
            continue
        row = rows[receiver]
        assert int(row["used"]) == used, (name, receiver, "used")
        response = np.clip((difference - median) / scale, -4, 4)
        fits = [
            _scores(energy[:split], response[:split], p, receiver)[0] for p in range(32)
        ]
        phase = int(np.argmax(fits))
        assert int(row["phase"]) == phase, (name, receiver, row["phase"], phase)
        x, y = (
            _scores(
                energy[s : s + length],
                response[s : s + length],
                phase,
                receiver,
                exhaustive,
            )
            for s in (split, split + length)
        )
        expected = {
            "noise_scale": scale,
            "fit": fits[phase],
            "first": x[0],
            "second": y[0],
        }
        if exhaustive:
            # Materialize all ordered shift pairs, including the observed one.
            scores = x[:, None] + y[None, :]
            sigma = scores.std()
            centered = (
                (scores - scores.mean()) / sigma
                if sigma > 1e-14
                else np.zeros_like(scores)
            )
            expected.update(
                shift_p=np.mean(scores >= scores[0, 0] - 2e-12),
                z=centered[0, 0],
                earlier_z=centered[-1, -1],
            )
        for field, value in expected.items():
            saved = float(row[field])
            assert np.isclose(saved, value, rtol=1e-10, atol=1e-12), (
                name,
                receiver,
                field,
                saved,
                value,
            )
