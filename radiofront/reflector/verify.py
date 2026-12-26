"""Independent checks of the folded echo integrals, template fits and rank tails."""

from math import comb, prod

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from signal_model import FACTORS, HERE, MASS, TSUN, K, read, response


def rank_probability(sizes, wins):
    """Inclusion-exclusion on the bounded weak compositions for the reflected tail."""
    n = len(sizes)
    remaining = sum(sizes) - n - wins
    coeffs = {0: 1}
    for size in sizes:
        previous = coeffs.copy()
        for degree, c in previous.items():
            idx = degree + size
            if idx <= remaining:
                coeffs[idx] = coeffs.get(idx, 0) - c
    return sum(
        coef * comb(remaining - degree + n, n) for degree, coef in coeffs.items()
    ) / prod(sizes)


def check_ranks(visits, raw, p):
    results = pd.read_csv(HERE / "results.csv")
    median = np.array(
        [np.median(raw[q.start : q.start + q.n, 0]) for q in visits.itertuples()]
    )
    np.testing.assert_allclose(median, visits.median_chi)
    for result in results.itertuples():
        band = visits[visits.band == result.band]
        counts = []
        wins = 0
        dt = {"late": 30, "early": -30}.get(result.clock, 0) / p["seconds"]
        phi = {"eighth": 0.125, "quarter": 0.25}.get(result.clock, 0)
        for _, g in band.groupby((band.mjd.diff() > 0.2).cumsum()):
            if len(g) < 3:
                continue
            u = (g.phase.to_numpy() + dt - phi) % 1
            near = np.array([0.25, 0.75])
            dist = abs(u[:, None] - near)
            j, k = np.unravel_index(dist.argmin(), dist.shape)
            if dist[j, k] * p["seconds"] > g.duration.iloc[j] / 2:
                continue
            if (result.clock == "superior" and k) or (
                result.clock == "inferior" and not k
            ):
                continue
            counts.append(len(g))
            wins += int((g.median_chi < g.median_chi.iloc[j]).sum())
            if result.clock == "primary":
                assert g.role.iloc[j] == "target"
        assert wins == result.wins and len(counts) == result.sessions
        np.testing.assert_allclose(
            rank_probability(counts, wins), result.p, atol=1.0e-10
        )


def direct(phase, dt, p, sine, a):
    # Direct 524,288-point midpoint Fourier integrals. Avoid a gridded delay density.
    n = 2**19
    t = phase + (np.arange(n) + 0.5 - n / 2) * (dt / (p["seconds"] * n))
    z = np.exp(-2j * np.pi * p["F0"] * a * (1 - sine * np.sin(2 * np.pi * t)))
    power = z.copy()
    result = []
    for _ in range(K):
        result.append(power.mean())
        power *= z
    return np.array(result)


def refit(profile, h, f, extra):
    """Fit the three parameters using shifts and projections in the time domain."""
    k = np.arange(1, K + 1)
    n = len(profile)

    def pulse(harmonics):
        return np.fft.irfft(np.r_[0, harmonics], n=n)

    spectrum = np.fft.rfft(profile)[1 : K + 1]
    normal = pulse(spectrum)
    full = pulse(spectrum * (1 + f * h * np.exp(-2j * np.pi * k * extra)))
    norm = normal @ normal
    center = np.argmax(np.fft.irfft(np.conj(np.fft.rfft(normal)) * np.fft.rfft(full)))

    def error(shift):
        m = pulse(spectrum * np.exp(-2j * np.pi * k * shift / n))
        residual = full - max(0, full @ m / norm) * m
        return residual @ residual / norm

    return minimize_scalar(error, bounds=(center - 1, center + 1), method="bounded").fun


def run():
    _, raw, profiles, p = read()
    visits = pd.read_csv(HERE / "visits.csv")
    check_ranks(visits, raw, p)
    with np.load(HERE.parent / "scratch" / "orbital_echo.npz") as f:
        orbit = f["cycles"] % 1
        energy = f["energy"]
        offsets = f["offsets"]
    errors = []
    fits = []
    for i in (0, 10, 15):
        sine = np.sin(np.arccos((i + 0.5) / 16))
        a = (TSUN * MASS * (p["seconds"] / (2 * np.pi)) ** 2) ** (1 / 3)
        for _ in range(10):
            # Kepler's equation for total separation, substituting measured pulsar axis.
            a = (
                TSUN
                * MASS
                * (p["seconds"] / (2 * np.pi)) ** 2
                / (1 - p["A1"] / (sine * a))
            ) ** (1 / 3)
        for band in (0, 1):
            data = visits[visits.band == band]
            for j in [
                data.delta_seconds.abs().idxmin(),
                data.delta_seconds.abs().idxmax(),
            ]:
                dt = visits.duration.iloc[j]
                exact = direct(orbit[j], dt, p, sine, a)
                estimated = response(orbit[[j]], np.array([dt]), p, sine, a)[0]
                errors.append(np.max(abs(exact - estimated)))
                for factor in [1, 10]:
                    computed = refit(profiles[band], exact, factor, offsets[i, 0])
                    stored = energy[8 * i, np.flatnonzero(FACTORS == factor)[0], j]
                    fits.append(abs(computed - stored))
    print("Maximum complex coefficient error", max(errors))
    print("Maximum fitted energy difference", max(fits))
    assert max(errors) < 1.0e-5 and max(fits) < 1.0e-4
    print(
        "Verified all rank tails, 768 transfer coefficients and 24 independent template fits."
    )


if __name__ == "__main__":
    run()
