"""Verify the stored bounds and a separate direct least-squares reduction."""

import numpy as np
import pandas as pd

from colour import CASES, basis
from observe import angle, design, normal_blocks, rotate
from passbands import PERIOD, T0
from retrieve import ROOT
from roche import Binary


class ArchivedBinary(Binary):
    # The published companion values allow verification without downloading
    # either the Montréal cooling grid or the PHOENIX atmosphere files.
    model = (
        pd.read_csv(ROOT / "models_orbit.csv").drop_duplicates("mass").set_index("mass")
    )

    @property
    def tempwd(self):
        return self.model.at[self.mass, "WD_temperature"]

    @property
    def rwd(self):
        return self.model.at[self.mass, "WD_radius"]


def linear_test():
    rng = np.random.default_rng(51599)
    t = T0 + rng.random(2000) * 17.0
    day = np.floor((t - t.min()) / 2).astype(int)
    X = design(t, 4, 120.0)
    keep = rng.random(len(t)) > 0.2
    y = X @ np.arange(8) + rng.standard_normal(len(t))
    Z, z, _ = normal_blocks(day, t, X, y, keep)
    got = np.linalg.lstsq(Z[keep], z[keep], rcond=None)[0]
    W = np.column_stack(
        [
            v
            for j in np.unique(day)
            for v in [(day == j) * 1.0, (day == j) * (t - t.min())]
        ]
    )
    expected = np.linalg.lstsq(np.column_stack([X, W])[keep], y[keep], rcond=None)[0][
        :8
    ]
    np.testing.assert_allclose(got, expected, atol=1.0e-10)
    shift = 0.032
    Xp = design(t + shift * PERIOD, 4, 120.0)
    alt = rotate(got[None, :], np.array([2 * np.pi * shift]))[0]
    np.testing.assert_allclose(Xp @ alt, X @ got, atol=2.0e-6)
    print("Explicit trend regressors and shifted-clock sign agree")


def coefficients():
    t = pd.read_csv(ROOT / "response.csv")
    assert len(t) == 5
    assert np.max(abs(t.in_C3 - t.out_C3)) < 1.0e-6
    assert np.max(abs(t.in_S3 - t.out_S3)) < 1.0e-6
    assert np.max(t.max_other) < 1.0e-6
    s = pd.read_csv(ROOT / "spot_bounds.csv")
    assert s.max_error_ppm.max() < 0.01
    print("Injected coefficients and reconstructed spot maps agree")


def verify_bounds():
    # Rebuild the per-cell coefficients independently from the archived times.
    scans = pd.read_csv(ROOT / "paired_scans.csv")
    a = angle(scans.bjd.to_numpy())
    X = np.column_stack([np.ones(len(a)), np.cos(a), np.sin(a)])
    fit = np.linalg.lstsq(X, scans[["W2", "W3"]].to_numpy(), rcond=None)[0]
    target = fit[1] / fit[0]
    reported = pd.read_csv(ROOT / "paired.csv").C1.to_numpy()
    np.testing.assert_allclose(
        np.r_[target, target[1] - target[0]], reported, atol=1.0e-7
    )
    assert np.min(target) > 0
    limits = pd.read_csv(ROOT / "limits.csv").query("at_observation").set_index("case")
    check = pd.read_csv(ROOT / "certificate.csv")
    for row in check.itertuples():
        par = CASES[row.case].copy()
        b = ArchivedBinary(**vars(par.pop("b", Binary())))
        x, y = basis(a, b, **par)
        cap = limits.loc[row.case]
        assert cap.multiplier >= 0
        test = (
            y[1]
            - cap.multiplier * (x[1] - cap.cap_W2 * x[0])
            - (cap.max_W3 + 1.0e-7) * y[0]
        )
        assert np.max(test, axis=0).sum() <= 0
        lmb = row.multiplier
        gap = row.max_difference
        # The displayed timestamps are rounded to 14 significant digits,
        # so allow a 0.1 ppm margin when checking the archived inequality.
        assert (
            lmb >= 0
            and np.min(x[0], axis=0).sum() > 0
            and np.min(y[0], axis=0).sum() > 0
        )
        assert np.min(y[0] - lmb * x[0], axis=0).sum() > 0
        surplus = np.max(y[1] - lmb * x[1] - (gap + 1.0e-7) * y[0], axis=0).sum()
        assert surplus <= 0
    print(f"Verified the signed-colour inequality for {len(check)} cases")


if __name__ == "__main__":
    linear_test()
    coefficients()
    verify_bounds()
