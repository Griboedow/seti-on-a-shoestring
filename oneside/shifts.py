"""Randomize orbital phase independently by visit. Run this file for synthetic checks."""
import operator

import numpy as np

TAU = 2 * np.pi


def _moments(era):
    p, y, visit = (np.asarray(x) for x in era)
    if p.ndim != 1 or p.shape != y.shape or p.shape != visit.shape:
        raise ValueError("Each era requires three equally sized 1D arrays")
    if not (np.isfinite(p).all() and np.isfinite(y).all() and np.isfinite(visit).all()):
        raise ValueError("Expected finite phases, flux ratios and visit IDs")
    _, group = np.unique(visit, return_inverse=True)
    y = y.astype(float)
    if y.size:
        y -= y.mean()  # The fitted intercept absorbs any constant.
    z = np.exp(1j * TAU * (p.astype(float) % 1))

    def sums(x):
        return np.bincount(group, weights=x.real) + 1j * np.bincount(group, weights=x.imag)

    z2 = z * z
    return len(p), y.sum(), sums(z), sums(z2), sums(z2*z), sums(z2*z2), sums(y*z), sums(y*z2)


def _project(moments, shift, direction):
    """Rotate visit sums, then construct the five-column normal equations."""
    n, total, a, b, c, d, ya, yb = moments
    rot = np.exp(1j * TAU * shift)
    twice = rot * rot

    def combine(r, weights):
        return np.einsum("ij,j->i", r, weights)

    u, v = combine(rot, a), combine(twice, b)
    w, z = combine(twice * rot, c), combine(twice * twice, d)
    h, k = combine(rot, ya), combine(twice, yb)
    # Columns: constant, cos(theta), sin(theta), cos(2 theta), sin(2 theta).
    gram = np.empty((len(rot), 5, 5))
    gram[:, 0, 0] = n
    gram[:, 0, 1:] = np.stack((u.real, u.imag, v.real, v.imag), axis=1)
    gram[:, 1, 1] = (n + v.real) / 2
    gram[:, 2, 2] = (n - v.real) / 2
    gram[:, 1, 2] = v.imag / 2
    gram[:, 3, 3] = (n + z.real) / 2
    gram[:, 4, 4] = (n - z.real) / 2
    gram[:, 3, 4] = z.imag / 2
    gram[:, 1, 3] = (u.real + w.real) / 2
    gram[:, 1, 4] = (u.imag + w.imag) / 2
    gram[:, 2, 3] = (w.imag - u.imag) / 2
    gram[:, 2, 4] = (u.real - w.real) / 2
    i, j = np.triu_indices(5, 1)
    gram[:, j, i] = gram[:, i, j]
    # Eigenvalues of X.T @ X are squared singular values of X.
    eig = np.linalg.eigvalsh(gram)
    good = eig[:, -1] <= 64 * eig[:, 0]
    out = np.full(len(rot), np.nan)
    if good.any():
        rhs = np.column_stack((np.full(len(rot), total), h.real, h.imag, k.real, k.imag))
        beta = np.linalg.solve(gram[good], rhs[good, :, None])[:, :, 0]
        out[good] = beta[:, 1] * direction[0] + beta[:, 2] * direction[1]
    return out


def null(before, after, phase, sign, seed, reps=4095):
    """Return valid signed changes in draw order, with all phases in cycles.

    Each tuple contains (phase_cycles, log_flux_ratio, visit). Each draw uses
    independent U[0,1) offsets in sorted visit order, before then after.
    A visit ID shared between eras receives two independent offsets.
    """
    reps = operator.index(reps)
    if reps < 0 or sign not in (-1, 1) or not np.isfinite(phase):
        raise ValueError("Expected nonnegative reps, sign +1 or -1 and a finite phase")
    first, second = _moments(before), _moments(after)
    if min(first[0], second[0]) < 5 or not reps:
        return np.empty(0)
    angle = TAU * (float(phase) % 1)
    direction = np.cos(angle), np.sin(angle)
    split = len(first[2])
    nvisit = split + len(second[2])
    rng = np.random.default_rng(seed)
    out = np.empty(reps)
    batch = min(4096, max(1, 262144 // nvisit))
    for start in range(0, reps, batch):
        offsets = rng.random((min(batch, reps - start), nvisit))
        left = _project(first, offsets[:, :split], direction)
        right = _project(second, offsets[:, split:], direction)
        out[start:start + len(offsets)] = sign * (right - left)
    return out[np.isfinite(out)]


def _slow(before, after, phase, sign, seed, reps):
    """Reference using a separate direct least-squares fit for each era and draw."""
    rng = np.random.default_rng(seed)
    direction = np.array([np.cos(TAU*phase), np.sin(TAU*phase)])
    result = []
    for _ in range(reps):
        fits = []
        for p, y, visit in (before, after):
            ids, group = np.unique(visit, return_inverse=True)
            a = TAU * ((p % 1) + rng.random(len(ids))[group])
            x = np.column_stack((np.ones(len(a)), np.cos(a), np.sin(a), np.cos(2*a), np.sin(2*a)))
            if np.linalg.cond(x) <= 8:
                fits.append(np.linalg.lstsq(x, y, rcond=None)[0][1:3])
        if len(fits) == 2:
            result.append(sign * ((fits[1] - fits[0]) @ direction))
    return np.asarray(result)


def _check():
    rng = np.random.default_rng(745)
    visit = np.repeat([28, -5, 71, 8], [11, 6, 9, 7])
    p = rng.random(len(visit)) + rng.integers(-500, 500, len(visit))
    y = .2 + .08 * np.cos(TAU*(p - .23)) + rng.normal(0, .03, len(p))
    before = p, y, visit
    after = .25 * p % .32, y[::-1], visit[::-1]
    args = before, after, .18, -1, 711, 4137
    actual = null(*args)
    reference = _slow(*args)
    assert 0 < len(actual) < args[-1]
    np.testing.assert_allclose(actual, reference, rtol=1e-11, atol=1e-13)
    np.testing.assert_array_equal(null(*args), actual)
    np.testing.assert_array_equal(null(before, after, .18, 1, 711, 4137), -actual)
    singular = np.zeros_like(p), y, np.zeros_like(visit)
    assert not len(null(before, singular, 0, 1, 3, 51))
    assert not len(null(before, after, 0, 1, 3, 0))
    print(f"{len(actual)}/{args[-1]} valid, max absolute error {max(abs(actual-reference)):.3g}")


if __name__ == "__main__":
    _check()
