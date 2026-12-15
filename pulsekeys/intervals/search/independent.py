"""Independent likelihood and exact signed-rank checks for the variable clock."""

from itertools import product
from math import exp, log

import numpy as np


def direct(raw, short=2, long=5, amp=1.5):
    """Score each complete block by summing future event paths backwards."""
    x = np.asarray(raw, dtype=float)
    if x.ndim != 1 or not 1 <= short < long:
        raise ValueError("Expected a vector and positive increasing delays")
    count = len(x) // 32
    if not count:
        return np.empty(0)
    gates = x[: count * 32].reshape(count, 32)[:, 2:30]
    if not np.isfinite(gates).all():
        raise ValueError("Nonfinite contrast inside the observed window")
    residual = gates - np.median(gates, axis=1, keepdims=True)
    noise = 1.4826 * np.median(np.abs(residual), axis=1, keepdims=True)
    normalized = np.divide(
        residual, noise, out=np.zeros_like(residual), where=noise > 0
    )
    a = np.clip(normalized, -3, 3).T
    values = np.stack((a, -a, a[::-1], -a[::-1]), axis=1)

    # Given an event at t, the next event is at t+short or t+long. If it
    # falls outside the observed interval, the unobserved suffix weighs one.
    plus = 0.5 * np.exp(amp * values - 0.5 * amp**2)
    minus = 0.5 * np.exp(-amp * values - 0.5 * amp**2)
    future = np.ones((len(a) + long, 4, count))
    for t in reversed(range(len(a))):
        future[t] = plus[t] * future[t + short] + minus[t] * future[t + long]

    # Sum over the residual time to the first event in a stationary stream.
    wait = np.where(np.arange(long) < short, 2.0, 1.0) / (short + long)
    f, neg, rev, neg_rev = np.log(np.einsum("i,ijk->jk", wait, future[:long]))
    return ((f - neg) - (rev - neg_rev)) / 2


def _subsets(weights):
    """List subset totals with multiplicity, including the empty subset."""
    choices = np.zeros(1, dtype=np.int64)
    for weight in weights:
        choices = np.concatenate((choices, choices + weight))
    return choices


def exact(values):
    """Inclusive two-sided signed-rank probability for at most 31 nonzero values."""
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Expected a finite vector")
    x = x[x != 0]
    n = len(x)
    if n > 31:
        raise ValueError("The exact check supports up to 31 nonzero values")
    if n == 0:
        return 1.0

    # Twice the midrank is the sum of the first and last rank of each tie.
    a = np.abs(x)
    first = 1 + np.count_nonzero(a[:, None] > a, axis=1)
    last = np.count_nonzero(a[:, None] >= a, axis=1)
    weights = first + last
    cutoff = min(weights[x < 0].sum(), weights[x > 0].sum())

    # Enumerate two half-lists and count compatible pairs in the lower tail.
    # Sign reversal bijects the two tails, which overlap only at the center.
    left = _subsets(weights[: n // 2])
    right = np.sort(_subsets(weights[n // 2 :]))
    lower = np.searchsorted(right, cutoff - left, side="right").sum()
    return min(1.0, int(lower) / (1 << (n - 1)))


def self_test():
    """Compare with explicit event trajectories and exhaustive small sign tests."""
    rng = np.random.default_rng(1285)
    x = rng.standard_normal(32 * 7 + 13)
    blocks = x[: 32 * 7].reshape(-1, 32)
    d = direct(x)
    np.testing.assert_allclose(direct(-x), -d, atol=1e-13)
    np.testing.assert_allclose(direct(blocks[:, ::-1].ravel()), -d, atol=1e-13)
    np.testing.assert_array_equal(direct(blocks.ravel()), d)
    np.testing.assert_array_equal(direct(np.ones(96)), np.zeros(3))
    assert direct(x[:31]).size == 0
    middle = x[2:30] - np.median(x[2:30])
    v = np.clip(middle / (1.4826 * np.median(abs(middle))), -3, 3)

    def exhaustive(a):
        # Trace each path until its next event leaves the 28-rotation window.
        def visit(t, weight):
            if t >= len(a):
                return weight
            up = weight * 0.5 * exp(1.5 * a[t] - 1.125)
            down = weight * 0.5 * exp(-1.5 * a[t] - 1.125)
            return visit(t + 2, up) + visit(t + 5, down)

        return log(sum(visit(t, w / 7) for t, w in enumerate((2, 2, 1, 1, 1))))

    truth = exhaustive(v) - exhaustive(-v) - exhaustive(v[::-1]) + exhaustive(-v[::-1])
    np.testing.assert_allclose(d[0], truth / 2, atol=1e-13)
    assert exact([]) == exact([0, 0, 0]) == exact([1, -1]) == 1
    assert exact(np.arange(1, 32)) == 2**-30
    for n in range(1, 12):
        data = rng.integers(-3, 4, size=n)
        nonzero = data[data != 0]
        order = sorted(abs(nonzero).tolist())
        ranks = [
            np.mean([j for j, a in enumerate(order, 1) if a == abs(v)]) for v in nonzero
        ]
        limit = abs(np.dot(np.sign(nonzero), ranks))
        outcomes = [
            abs(np.dot(signs, ranks)) for signs in product((-1, 1), repeat=len(ranks))
        ]
        assert exact(data) == np.mean(np.asarray(outcomes) >= limit)


if __name__ == "__main__":
    self_test()
