"""Falsification tests for the three-band and held-out visit statistics."""
import numpy as np
import pandas as pd
from scipy.stats import norm

from signals import (REFERENCE, columns, combine, combined_record, covariance,
                     fit, select, spectra)
from visits import atmospheric_fit, visit_rows, visits

SEED = 325183
DRAWS = 50000


def spot_depth(wavelength, temperature, coverage=.1, star=3500., unspotted=2800.):
    # Planck intensities at fixed wavelength. This only tests smooth continua.
    nm_k = 14387.76877
    ratio = np.expm1(nm_k / (star * wavelength)) / np.expm1(nm_k / (temperature * wavelength))
    return unspotted / (1. - coverage + coverage * ratio)


def spot_checks(group, rows, f):
    x = rows.wave_um.to_numpy()
    result = []
    for temp in (2500., 3000., 4000.):
        y = spot_depth(x, temp)
        bias = f.weights @ y
        result.append(dict(group=group, photosphere_k=3500, other_k=temp,
                           filling_fraction=.1, apparent_coefficient=bias, apparent_z=bias/f.error))
    return result


def pooled(fits, arr):
    variance = np.array([f.error ** 2 for f in fits])
    weights = (1 / variance) / np.sum(1 / variance)
    return (arr @ weights) * np.sqrt(np.sum(1. / variance))


def simulate(name, groups, fits, rng, corr):
    # Draw coefficient errors from the exact Gaussian projection of each
    # covariance through the per-band GLS weights. Original reductions are
    # never pooled. Within the two MIRI regions we include cross-edge noise.
    k = len(fits)
    amplitudes = np.array([f.error for f in fits])
    projected = np.zeros((k, k))
    for j, (rows, f) in enumerate(zip(groups, fits)):
        x, _, _, e = columns(rows)
        projected[j, j] = f.weights @ covariance(x, e, corr) @ f.weights
    if name == "three_band" and corr:
        union = pd.concat(groups[1:])
        x, _, _, e = columns(union)
        cov = covariance(x, e, corr)
        mid = len(groups[1])
        W = np.zeros((2, len(x)))
        W[0, :mid] = fits[1].weights
        W[1, mid:] = fits[2].weights
        projected[1:, 1:] = W @ cov @ W.T
    noise = rng.multivariate_normal(np.zeros(k), projected, size=DRAWS)
    records = []
    threshold = norm.isf(.05)
    for a in [0., 10., 20., 50., 100., 200., 400., 600.]:
        draws = a + noise
        passed = (draws / amplitudes > threshold).all(axis=1)
        joint_z = pooled(fits, draws)
        records.append(dict(test=name, noise_corr=corr, amplitude=a, draws=DRAWS,
                            all_positive_5pc=passed.mean(), pooled_5pc=(joint_z > threshold).mean(),
                            pooled_3sigma=(joint_z > 3.).mean(),
                            largest_signal_ppm=a * max(np.max(f.shape) for f in fits)))
    return records


def shifted(original, held):
    results = []
    for delta in np.arange(-60, 61):
        stretch = 1. + delta / 1000.
        f = [fit(data, label, stretch=stretch) for (label, data) in original.items()]
        h = [atmospheric_fit(data, stretch=stretch) for data in held]
        a, e = combine([r.coef for r in h], [r.error for r in h])
        results.append(dict(stretch=stretch, near=f[0].z, blue=f[1].z, red=f[2].z,
                            weakest_z=min(r.z for r in f),
                            common_z=combined_record(f)["common_z"], held_z=a / e))
    return pd.DataFrame(results)


def block_randomization(groups, fits, rng, n=19999):
    # Shift the entire sequence of standardized residuals after fitting
    # the nuisance-only model. Treat this as a diagnostic, not exact inference.
    null = []
    for rows, f in zip(groups, fits):
        x, w, y, error = columns(rows)
        # Reconstruct the fitted nuisance-only model in the same design by
        # subtracting the component perpendicular to its column space.
        projected_shape = (f.cov @ f.weights) / (f.error ** 2)
        nuisance_fit = f.model - f.coef * projected_shape
        residual = (y - nuisance_fit) / error
        draw = rng.integers(len(y), size=n)
        rolled = residual[(np.arange(len(y)) + draw[:, None]) % len(y)]
        null.append(rolled @ (error * f.weights))
    null = np.stack(null, axis=1)
    observed = np.array([f.coef for f in fits])
    scores = pooled(fits, null)
    actual = pooled(fits, observed)
    return dict(observed=actual, null_draws=n, shifted_sd=np.std(scores),
                shifted_p=(1 + np.sum(scores >= actual-1e-10)) / (1 + n))


def main():
    data = spectra()
    table = visits()
    original = {k: select(data, k, v) for k, v in REFERENCE.items()}
    f = [fit(d, key) for key, d in original.items()]
    held = [visit_rows(table, "Eureka", v) for v in ("C2", "C3")]
    h = [atmospheric_fit(d) for d in held]
    rng = np.random.default_rng(SEED)
    groups = list(original.values())
    results, spots, shifts = [], [], []
    for label, rows, fits in [("three_band", groups, f), ("new_visits", held, h)]:
        for corr in [0., .5]:
            results.extend(simulate(label, rows, fits, rng, corr))
        shifts.append(dict(test=label, **block_randomization(rows, fits, rng)))
    for group, rows, model in zip([*original, "C2", "C3"], groups + held, f + h):
        spots.extend(spot_checks(group, rows, model))
    simulated = pd.DataFrame(results)
    simulated.to_csv("recovery.csv", index=False, float_format="%.9g")
    pd.DataFrame(spots).to_csv("stellar.csv", index=False, float_format="%.9g")
    pd.DataFrame(shifts).to_csv("rotations.csv", index=False, float_format="%.9g")
    print(simulated.query("noise_corr == 0").round(4).to_string(index=False))
    wrong = shifted(original, held)
    wrong.to_csv("wavelength_controls.csv", index=False, float_format="%.9g")
    nominal = wrong[wrong.stretch == 1.].iloc[0]
    other = wrong[wrong.stretch != 1.]
    print("Wrong-wavelength responses at least as large as true alignment")
    print((other >= nominal).sum().to_dict())
    print(shifts)


if __name__ == "__main__":
    main()
