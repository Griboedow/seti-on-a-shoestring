"""Does Visit 104 explain the spectral transfer? Visit labels are not chronological."""
from itertools import permutations

import numpy as np
import pandas as pd

from fit import HERE, VISITS, archive
from spectrum import direction, predictions, spectra
from transfer_spectrum import predict


def fit_linear(wave, y, sigma, v, degree):
    n, m = y.shape
    common = np.repeat(np.eye(n), m, axis=0)
    design = [common, common*np.tile(v, n)[:, None]]
    for power in range(degree+1):
        col = np.tile(np.eye(m), (n, 1))
        design.append(col*np.repeat(wave-wave.mean(), m)[:, None]**power)
    a = np.column_stack(design)/sigma.reshape(-1, 1)
    target = (y/sigma).ravel()
    beta, _, rank, _ = np.linalg.lstsq(a, target, rcond=1e-10)
    r = target-a@beta
    assert rank == 2*n+(m-2)*(degree+1)
    if degree == -1:
        np.testing.assert_allclose(r@r, predict(y, sigma, v)[1].sum())
    return float(r@r), int(len(r)-rank)


def run(z, item):
    tag = item.team
    mode = "reciprocal"
    wave, y, sigma = spectra(z, tag, mode, True)
    _, t, e = spectra(z, tag, mode, False)
    v = np.array([getattr(item, "v"+key) for key in VISITS])
    tests = []
    for degree in [-1, 0, 1]:
        primary, dof = fit_linear(wave, y, sigma, v, degree)
        single = [fit_linear(wave, y, sigma, r, degree)[0] for r in np.eye(4)]
        tests.append(dict(team=tag, degree=degree, dof=dof, primary=primary,
                          best="v"+VISITS[np.argmin(single)],
                          **dict(zip(["q"+key for key in VISITS], single))))
    # Remove 104 (July), retaining the existing four-way intersection of valid bins.
    vector, fraction = direction(t[:, :3], e[:, :3])
    orders = np.array(list(permutations(vector)))
    y3, s3 = y[:, :3], sigma[:, :3]
    _, sums, flat = predict(y3, s3, orders)
    q = sums.sum(axis=1)
    remaining = q[:, None]-sums
    theta = np.deg2rad(np.arange(1800)*.1)
    u = np.array([1., -1., 0.])/np.sqrt(2)
    a = np.array([1., 1., -2.])/np.sqrt(6)
    points = np.cos(theta[:, None])*u+np.sin(theta[:, None])*a
    free = predict(y3, s3, points)[1].sum(axis=1)
    r = dict(team=tag, fraction=fraction, n=len(wave), flat=flat.sum(), fitted=q[0],
             optimum=free.min(), rank=int((q <= q[0]+1e-8).sum()),
             first_without_one=int(((remaining <= remaining[0]+1e-8).sum(axis=0) == 1).sum()))
    return tests, r


if __name__ == "__main__":
    with archive() as z:
        data = predictions(z)
        out = [run(z, item) for item in data[data["mode"] == "reciprocal"].itertuples()]
    comp = pd.DataFrame([s for p, r in out for s in p])
    other = pd.DataFrame([r for p, r in out])
    for name, table in [("single", comp), ("three", other)]:
        table.to_csv(HERE/(name+".csv"), index=False, float_format="%.13g")
        print(table.round(2).to_string(index=False))
