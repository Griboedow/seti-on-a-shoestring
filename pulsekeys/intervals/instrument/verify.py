"""Audit the published diagnostic tables without network access or PSRFITS data."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return np.loadtxt(HERE / (name + ".csv"), skiprows=1, delimiter=",")


def main():
    report = json.loads((HERE / "diagnostic.json").read_text())
    h = read("harmonics")
    sectors = read("sectors")
    shapes = read("profile")
    coverage = read("map")
    assert h.shape == (32, 4) and sectors.shape == (16, 5)
    assert shapes.shape == (256, 5) and coverage.shape == (128, 17)
    assert all(np.isfinite(a).all() for a in (h, sectors, shapes, coverage))
    assert np.array_equal(h[:, 0], np.arange(1, 33))
    f = np.sum(h[:, 0] * h[:, 1] * h[:, 2] ** 2) / np.sum((h[:, 0] * h[:, 2]) ** 2)
    np.testing.assert_allclose(f, report["comb"]["frequency_hz"], rtol=1e-8)
    np.testing.assert_allclose(
        (h[:, 1] * report["target"]["period_s"] + 0.5) % 1 - 0.5, h[:, 3], atol=1e-8
    )
    np.testing.assert_allclose(sectors[:, 0], 64 * np.arange(16))
    np.testing.assert_allclose(sectors[:, 1], 64 * np.arange(1, 17))
    assert np.all(sectors[:, 2:4] > 0)
    np.testing.assert_allclose(
        [min(sectors[:, 4]), max(sectors[:, 4])],
        [
            report["second_half_sector_min_sigma"],
            report["second_half_sector_max_sigma"],
        ],
    )
    r = np.corrcoef(shapes[:, [1, 3, 4, 2]].T)[:3, 3]
    np.testing.assert_allclose(
        r,
        [
            report["profile"]["correlation"],
            *report["profile"]["half_correlations_fixed_shift"],
        ],
    )
    timing = report["timing"]
    p = np.array([1 / f, report["comparison"]["period_s"]])
    corrected = p * (1 + np.array(timing["correction_m_s"]) / 299792458.0)
    np.testing.assert_allclose(corrected, timing["corrected_periods_s"], rtol=1e-8)
    np.testing.assert_allclose(
        (corrected[1] / corrected[0] - 1) * 1e6,
        timing["corrected_delta_ppm"],
        atol=0.0001,
    )
    print(
        f"Verified the diagnostic tables. Extra pulse rate {f:.7f} Hz, shape correlation {r[0]:.5f}."
    )


if __name__ == "__main__":
    main()
