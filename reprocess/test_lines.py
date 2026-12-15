"""Synthetic and independent numerical checks on the spectral observables."""

import unittest

import numpy as np
import pandas as pd

from line_tools import ALPHA, HELIUM, LITHIUM, C, li_reference, spectral_indices
from lines import FOCUS, ROOT, analyze


def toy():
    w = np.arange(6500.0, 6770.0, 0.05)
    v = (w / ALPHA - 1) * C
    f = (
        1.0
        + np.where((v < -75) & (v > -375), 2.0, 0.0)
        + np.where((v > 75) & (v < 375), 1.0, 0.0)
    )
    f += 0.4 * np.exp(-0.5 * ((w - HELIUM) / 0.4) ** 2) - 0.32 * np.exp(
        -0.5 * ((w - LITHIUM) / 0.32) ** 2
    )
    return w * 1.00008, f, np.ones_like(w, bool)


class Checks(unittest.TestCase):
    def test_sign_and_integral(self):
        x = toy()
        k = li_reference([x] * 3)
        self.assertAlmostEqual(k, 1.00008, delta=0.03 / LITHIUM)
        r, _ = spectral_indices(x, k)
        self.assertAlmostEqual(r["blue"], ALPHA * 500 / C, delta=0.002)
        self.assertAlmostEqual(r["red"], ALPHA * 250 / C, delta=0.002)
        self.assertGreater(r["he"], 0)
        self.assertGreater(r["li"], 0)

    def test_coverage_and_spike(self):
        w, f, v = toy()
        ref, _ = spectral_indices((w, f, v), 1.00008)
        f[np.argmin(abs(w / 1.00008 - 6558))] = 5000.0
        spike, _ = spectral_indices((w, f, v), 1.00008)
        self.assertAlmostEqual(ref["wing"], spike["wing"], delta=0.0001)
        v[(w > 6557) & (w < 6559)] = False
        bad, _ = spectral_indices((w, f, v), 1.00008)
        self.assertTrue(np.isnan(bad["wing"]))

    def test_offline_products(self):
        if (
            not (ROOT / "eso_products.csv").exists()
            or not (ROOT / "scratch" / "giraffe").is_dir()
        ):
            self.skipTest("Retrieve the ESO products first")
        profiles, frame, daily, _, _, _, _ = analyze()
        self.assertEqual(len(frame), 21)
        self.assertEqual(len(daily), 19)
        self.assertTrue((frame.grid_error_angstrom < 0.001).all())
        k = frame[frame.utc_day == FOCUS].index.item()
        v, r = profiles[k]
        # Independent dense quadrature on a velocity grid, with the wavelength
        # Jacobian in Angstrom per km/s. Uses the measured spectrum directly.
        g = np.linspace(100.0, 350.0, 20001)
        b = np.trapezoid(np.interp(-g, v, r) - 1, g) * ALPHA / C
        a = np.trapezoid(np.interp(g, v, r) - 1, g) * ALPHA / C
        self.assertAlmostEqual(b, frame.loc[k, "blue"], delta=0.0001)
        self.assertAlmostEqual(a, frame.loc[k, "red"], delta=0.0001)
        checks = pd.read_csv(ROOT / "line_checks.csv")
        self.assertFalse(checks.strong.any())


if __name__ == "__main__":
    unittest.main()
