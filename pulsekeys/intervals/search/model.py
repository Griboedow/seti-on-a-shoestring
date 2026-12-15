"""Likelihood contrast for a sign that predicts the next waiting time."""

from functools import lru_cache

import numpy as np

AMP = 1.5


def stationary(short, long):
    """Residual waiting time at an arbitrary observation onset."""
    assert 0 < short < long
    return np.where(np.arange(long) < short, 2.0, 1.0) / (short + long)


def standardize(raw):
    x = raw - np.median(raw, axis=-1, keepdims=True)
    s = 1.4826 * np.median(np.abs(x), axis=-1, keepdims=True)
    return np.divide(x, s, out=np.zeros_like(x), where=s > 0).clip(-3, 3)


def likelihood(x, short, long, amp):
    """Log likelihood relative to noise, marginalized over all latent paths."""
    # The longest scored stretch is only 28 bounded measurements.
    state = [np.full(x.shape[:-1], p) for p in stationary(short, long)]
    factor = 0.5 * np.exp(-0.5 * amp**2)
    for value in np.moveaxis(np.exp(x * amp), -1, 0):
        weight = state[0] * factor
        state = state[1:] + [weight / value]
        state[short - 1] = state[short - 1] + weight * value
    return np.log(sum(state))


def contrasts(raw, short=2, long=5, amp=AMP):
    """Return one time-antisymmetric value per complete 32-rotation block."""
    raw = np.asarray(raw, dtype=float)
    n = raw.shape[-1] // 32
    x = raw[..., : n * 32].reshape(*raw.shape[:-1], n, 32)[..., 2:30]
    x = standardize(x)
    views = np.stack((x, -x, x[..., ::-1], -x[..., ::-1]))
    a, b, c, d = likelihood(views, short, long, amp)
    return ((a - b) - (c - d)) * 0.5


@lru_cache(maxsize=256)
def tails(weights):
    """Exact counts for all signed-rank assignments, including tied ranks."""
    pmf = np.array([1], dtype=np.int64)
    for w in weights:
        nxt = np.zeros(len(pmf) + w, dtype=np.int64)
        nxt[: len(pmf)] += pmf
        nxt[w:] += pmf
        pmf = nxt
    return np.cumsum(pmf[::-1])[::-1]


def signed_test(d):
    """Two-sided exact signed-rank test. Rank weights are doubled to avoid fractions."""
    d = np.asarray(d, dtype=float)
    if d.ndim != 1 or not 1 <= len(d) <= 31 or not np.isfinite(d).all():
        raise ValueError("Expected 1 to 31 finite group scores")
    use = d != 0
    values = np.abs(d[use])
    if not len(values):
        return {"z": 0.0, "p": 1.0, "positive": 0, "negative": 0, "nonzero": 0}
    order = values.argsort()
    ranks = np.empty(len(values), dtype=int)
    ranks[order] = 2 * np.arange(1, len(values) + 1)
    if np.any(np.diff(values[order]) == 0):
        _, inv, counts = np.unique(values, return_inverse=True, return_counts=True)
        ranks = (2 * counts.cumsum() - counts + 1)[inv]
    positive = d[use] > 0
    score = int(ranks[positive].sum())
    total = int(ranks.sum())
    counts = tails(tuple(sorted(map(int, ranks))))
    p = min(1.0, 2 * int(counts[max(score, total - score)]) / (2 ** len(ranks)))
    return {
        "z": float((2 * score - total) / np.linalg.norm(ranks)),
        "p": p,
        "positive": int(positive.sum()),
        "negative": int((~positive).sum()),
        "nonzero": len(values),
    }


def groups(d):
    """Retain every block in chronological groups small enough for exact ranks."""
    return (
        d
        if len(d) <= 31
        else np.array([np.mean(part) for part in np.array_split(d, 31)])
    )


def events(n, rng):
    """Continuous self-timed sequence with no reset at block boundaries."""
    start = int(rng.choice(5, p=stationary(2, 5)))
    signs = rng.choice([-1, 1], size=n // 2 + 2)
    t = start + np.r_[0, np.cumsum(np.where(signs[:-1] > 0, 2, 5))]
    valid = t < n
    return t[valid], signs[valid]
