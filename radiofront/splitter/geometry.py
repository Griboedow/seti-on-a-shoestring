"""Fit an exact sidereal phase to an already selected two-band ripple."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from inputs import HERE
from motion import OUTER, Observation, read

OMEGA = 2000 * np.pi / 86164.0905
METERS_PER_NS = 0.299792458
LENGTHS = METERS_PER_NS * np.array([0.0, 1 / OMEGA, 2 / OMEGA**2])
BOUNDS = [(42, 46), (-3, 0), (-2, 2)]


def basis(x):
    return np.column_stack(
        (
            np.ones_like(x),
            x * np.sinc(x * OMEGA / np.pi),
            x * x * np.sinc(x * OMEGA / (2 * np.pi)) ** 2,
        )
    )


def length(p):
    return np.linalg.norm(p * LENGTHS)


class Fringe:
    def __init__(self, source):
        self.name = source.band
        self.group = source.d["index"] // 128
        self.g = basis(source.time[OUTER])
        self.y = source.y[OUTER]
        self.wave = -2j * np.pi * source.freq
        self.use = np.ones(len(self.group), dtype=bool)
        delays = np.arange(3601) * 0.005 + 35.0
        phases = np.exp(self.wave[:, None] * delays)
        self.bank = np.array(
            [self.y[:, self.group == k] @ phases[self.group == k] for k in range(8)]
        )
        self.omit(-1)

    def omit(self, group):
        self.use = self.group != group
        self.lookup = self.bank[np.arange(8) != group].sum(axis=0) / self.use.sum()

    def coarse(self, p):
        point = (p @ self.g.T - 35) * 200
        i = point.astype(int)
        j = np.arange(len(self.g))
        z = self.lookup[j, i] + (point - i) * (
            self.lookup[j, i + 1] - self.lookup[j, i]
        )
        return abs(z.mean(axis=1)) ** 2

    def direct(self, p):
        wave = self.wave[self.use]
        products = np.exp(np.outer(self.g @ p, wave)) * self.y[:, self.use]
        z = products.mean()
        deriv = self.g.T @ np.mean(products * wave, axis=1) / len(self.g)
        return abs(z) ** 2, 2 * np.real(np.conj(z) * deriv)


def score(p, observations):
    total = 0.0
    gradient = np.zeros(3)
    for s in observations:
        value, diff = s.direct(p)
        total += value
        gradient += diff
    return -100 * total, -100 * gradient


def fit(observations, limit=np.inf):
    grid = np.stack(
        np.meshgrid(
            np.linspace(42, 46, 41),
            np.linspace(-3, 0, 61),
            np.linspace(-2, 2, 41),
            indexing="ij",
        ),
        axis=-1,
    ).reshape(-1, 3)
    grid = grid[np.linalg.norm(grid * LENGTHS, axis=1) <= limit]
    values = np.concatenate(
        [
            sum(s.coarse(sub) for s in observations)
            for sub in np.array_split(grid, 1 + len(grid) // 4096)
        ]
    )
    constraints = []
    if np.isfinite(limit):
        constraints = [
            {
                "type": "ineq",
                "fun": lambda p: 1 - (length(p) / limit) ** 2,
                "jac": lambda p: -2 * p * (LENGTHS / limit) ** 2,
            }
        ]
    efforts = []
    for _ in range(4):
        k = np.argmax(values)
        seed = grid[k]
        effort = minimize(
            score,
            seed,
            args=(observations,),
            method="SLSQP",
            jac=True,
            bounds=BOUNDS,
            constraints=constraints,
            options={"ftol": 1.0e-11, "maxiter": 200},
        )
        if np.isfinite(effort.fun) and length(effort.x) <= limit + 1.0e-5:
            efforts.append(effort)
        # Start from separated high-scoring regions to check for aliases.
        near = np.linalg.norm((grid - seed) / np.array([0.4, 0.15, 0.25]), axis=1) < 1.0
        values[near] = -np.inf
    best = min(efforts, key=lambda item: item.fun)
    assert best.success, best.message
    return best.x


def difference(p):
    x = np.linspace(-0.987229, 0.987229, 10001)
    shift = basis(x) @ p - np.polynomial.polynomial.polyval(x, p)
    return np.max(abs(shift)) * 2 * np.pi * 2.625


def validate(obs):
    p = np.array([43.7, -1.23, -0.31])
    grad = score(p, obs)[1]
    eps = 1.0e-6
    numerical = np.array(
        [
            (score(p + x, obs)[0] - score(p - x, obs)[0]) / (2 * eps)
            for x in eps * np.eye(3)
        ]
    )
    np.testing.assert_allclose(grad, numerical, rtol=1.0e-6, atol=1.0e-7)
    a = p[0]
    cosine = -2 * p[2] / OMEGA**2
    sine = p[1] / OMEGA
    x = np.linspace(-1.0, 1.0, 2049)
    exact = a + cosine * (np.cos(OMEGA * x) - 1) + sine * np.sin(OMEGA * x)
    np.testing.assert_allclose(exact, basis(x) @ p, atol=1.0e-12)
    np.testing.assert_allclose(length(p), METERS_PER_NS * np.hypot(sine, cosine))


def main():
    v, i = [], []
    for name in ["UHF", "S"]:
        raw = read(name, "VI")
        v.append(Fringe(Observation(name, raw[:, :, 0])))
        i.append(Fringe(Observation(name, raw[:, :, 1])))
    validate(v)
    rows = []
    for tag, obs in [("V", v), ("I", i)]:
        for limit in [np.inf, 13.5, 27.0]:
            p = fit(obs, limit)
            rows.append(
                [
                    tag,
                    limit,
                    *p,
                    length(p),
                    -score(p, v)[0] / 100,
                    -score(p, i)[0] / 100,
                    difference(p),
                ]
            )
    table = pd.DataFrame(
        rows,
        columns=[
            "trained",
            "max_length",
            "a",
            "b",
            "c",
            "length",
            "score_v",
            "score_i",
            "max_phase_difference",
        ],
    )
    table.to_csv(HERE / "sidereal.csv", index=False, float_format="%.10g")
    print(table.to_string(index=False), flush=True)
    records = []
    for tag, obs in [("V", v), ("I", i)]:
        for s in obs:
            for j in range(8):
                s.omit(j)
                p = fit(obs)
                records.append([tag, s.name, j, *p, length(p)])
            s.omit(-1)
    jack = pd.DataFrame(
        records, columns=["trained", "band", "omitted", "a", "b", "c", "length"]
    )
    jack.to_csv(HERE / "sidereal_blocks.csv", index=False, float_format="%.10g")
    print(jack.groupby("trained").length.agg(["min", "median", "max"]))


if __name__ == "__main__":
    main()
