"""Independent checks by finite enumeration, Fourier series and wrapped state recursion."""
from itertools import combinations, product
from math import erf, pi, sqrt

import numpy as np

import benchmark as b
import negative


DELTA, SIGMA = pi/32, pi/64
D = np.array([[1, -2, 1, 0], [0, 1, -2, 1]])
STEPS = np.tril(np.ones((4, 3)), -1)
TIME = np.arange(4)
TRIALS = 100_000


def weights(g):
    return D[1] - g*D[0]


def algebra():
    # Impulses inserted after each gain, from an explicit state transition matrix.
    for g in (-1, 1, 2, 4, 16):
        state = np.zeros((4, 3), int)
        for j in range(3):
            state[j+1] = g*state[j] + np.eye(3, dtype=int)[j]
        w = weights(g)
        assert w.sum() == w @ TIME == w @ (g**TIME) == 0
        np.testing.assert_array_equal(w @ state, [1, -2, 1])
        assert w @ w == 6*g*g + 8*g + 6
        assert w[-1] == 1
        for timing in range(3):
            assert w @ (g*state[:, timing]) == (g, -2*g, g)[timing]


def bounded():
    # Explicit simultaneous observations for every pair of passive codewords.
    approximants = np.stack(((1+TIME)/3, -.25+TIME/2, (TIME-1)/3), axis=1)
    np.testing.assert_allclose(D @ approximants, 0, atol=1e-15)
    codes = [(np.zeros(4), np.zeros(4))]
    for p, direction in product(range(3), (-1, 1)):
        codes.append((direction*STEPS[:, p], direction*approximants[:, p]))
    for (x, a), (y, c) in combinations(codes, 2):
        noise = ((y-c) - (x-a))/2
        assert abs(noise).max() <= 1/3 + 1e-15
        np.testing.assert_allclose(x-a+noise, y-c-noise, atol=1e-15)
    # Extreme points of the four-dimensional bounded error box.
    corners = np.array(list(product((-1, 1), repeat=4))) * .36*DELTA
    for g in (-1, 4):
        for bit in (-1, 1):
            r = -2*g*DELTA*bit + corners @ weights(g)
            assert np.all(-np.sign(g)*np.sin(r)*bit > 0)
    edge = np.array([-2, 3, 0, -1])
    assert edge.sum() == edge @ TIME == 0
    assert edge @ STEPS[:, 0] / abs(edge).sum() == 1/3


def multipliers(g, kind):
    if kind == "substeps":
        return {4: (2, 2), 1: (1, 1), -1: (1, -1)}[g]
    return (g,)


def variance(g, kind, ratio):
    state = 0.
    for step in multipliers(g, kind):
        if kind == "pre":
            state += (ratio*SIGMA)**2
        state *= step**2
        if kind in ("post", "substeps"):
            state += (ratio*SIGMA)**2
    return state


def passive(v):
    # Enumerate distances for every binary pair, allowing distinct kick times.
    cov = D @ (SIGMA**2*np.eye(4) + v*(STEPS @ STEPS.T)) @ D.T
    white = np.linalg.inv(np.linalg.cholesky(cov))
    words = DELTA * (white @ D @ STEPS).T
    choices = np.vstack((words, -words, np.zeros(2)))
    best = max(np.linalg.norm(x-y)/2 for x, y in combinations(choices, 2))
    np.testing.assert_allclose(best, np.linalg.norm(words[0]), atol=1e-14)
    np.testing.assert_allclose(best, np.linalg.norm(words[2]), atol=1e-14)
    return .5 + .5*erf(best/sqrt(2)), np.linalg.solve(cov, D @ STEPS[:, 0])


def fourier(g, v):
    # Fourier expansion of the sign-of-sine receiver, independent of the CDF sum.
    odd = np.arange(1., 402., 2.)
    m = 2*abs(g)*DELTA
    s2 = SIGMA**2 * sum(weights(g)**2) + v * sum(np.array([1, -2, 1])**2)
    terms = np.exp(-.5*s2*odd**2)*np.sin(m*odd)/odd
    return .5 + (2/pi)*terms.sum()


def simulate(g, kind, ratio, bit, rng, edge=None):
    # Directly wrap every state update. Constant drive per observed interval.
    alpha, beta, c, x = rng.uniform(-pi, pi, (4, len(bit)))
    z = []
    for j in range(4):
        z.append(np.exp(1j*(x+alpha+j*beta+rng.normal(0, SIGMA, len(bit)))))
        if j == 3:
            break
        if j == (0 if edge is not None else 1):
            x += bit*DELTA
        for step in multipliers(g, kind):
            if kind == "pre":
                x += rng.normal(0, ratio*SIGMA, len(bit))
            x = (step*x) % (2*pi)
            if kind in ("post", "substeps"):
                x += rng.normal(0, ratio*SIGMA, len(bit))
        x = (x+c) % (2*pi)
    if edge is None:
        phase = np.prod(np.array(z) ** weights(g)[:, None], axis=0)
        decision = -np.sign(g)*phase.imag
    else:
        first = np.angle(z[0]*z[2]*z[1].conj()**2)
        second = np.angle(z[1]*z[3]*z[2].conj()**2)
        decision = edge[0]*first + edge[1]*second
    return float((bit*decision > 0).mean())


def gaussian():
    rng = np.random.default_rng(81417)
    bit = rng.choice([-1, 1], size=TRIALS)
    worst = 0.
    for row in b.predictions():
        kind, ratio = row["placement"], row["tau_over_sigma"]
        for g, label in [(1, "rotation_middle_sine"), (4, "doubling_twice"), (-1, "conjugation")]:
            v = variance(g, kind, ratio)
            assert abs(fourier(g, v) - row[label]) < 2e-14
            rate = simulate(g, kind, ratio, bit, rng)
            worst = max(worst, abs(rate - row[label]))
        upper, edge = passive(variance(1, kind, ratio))
        assert abs(upper - row["rotation_best_upper"]) < 2e-14
        assert row["wrap_penalty_bound"] < 1e-12
        worst = max(worst, abs(simulate(1, kind, ratio, bit, rng, edge) - upper))
    assert abs(fourier(16, 0) - .5) < 1e-14 and worst < .010
    print(f"Fourier and linear-distance checks passed. Largest simulation error = {worst:.6f}.")


if __name__ == "__main__":
    b.run()
    algebra()
    bounded()
    gaussian()
    negative.run()
