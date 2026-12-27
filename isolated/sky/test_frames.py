"""Small synthetic fixtures for timing, sign, control apertures and masking."""

import unittest

import numpy as np
from measure import X, Y, analyze


def image():
    t = np.arange(-6, 7) / 48
    rng = np.random.default_rng(140)
    kernel = np.exp(-((X - 10) ** 2 + (Y - 10) ** 2) / 1.62)
    f = 10 + 40 * kernel + rng.normal(0, 0.1, (13, 21, 21))
    f += 37 * np.exp(-((X - 15) ** 2 + (Y - 15) ** 2) / 1.62)
    a = {
        "flux": f,
        "err": np.full_like(f, 0.1),
        "mask": np.zeros_like(f, bool),
        "x0": t * 0,
        "y0": t * 0,
        "x": t * 0 + 10,
        "y": t * 0 + 10,
        "quality": t * 0,
        "start": t - 1 / 96,
        "end": t + 1 / 96,
        "time": t,
    }
    return a, kernel / kernel.sum()


class Images(unittest.TestCase):
    def test_loss(self):
        a, k = image()
        normal = analyze(a, 0, 10)
        self.assertFalse(normal["pass"])
        self.assertTrue(normal["pass1800"])
        self.assertFalse(normal["pass40"])
        a["flux"][6] -= 9 * k
        q = analyze(a, 0, 10)
        self.assertTrue(q["pass"])
        self.assertLess(q["offset"], 1)
        self.assertEqual(q["field_hits"], 0)
        a["flux"][6] += 18 * k
        self.assertFalse(analyze(a, 0, 10)["pass"])

    def test_featureless_background(self):
        a, _ = image()
        a["flux"] -= 37 * np.exp(-((X - 15) ** 2 + (Y - 15) ** 2) / 1.62)
        q = analyze(a, 0, 10)
        # A scale fitted to empty sky lacks leverage. Require both reductions.
        self.assertFalse(q["pass1800"])
        self.assertGreater(q["noise"], q["sky_noise"] * 10)

    def test_timing(self):
        a, _ = image()
        self.assertEqual(analyze(a, 0.025, 1)["status"], "no covering exposure")
        a["quality"][6] = 8
        self.assertEqual(analyze(a, 0, 1)["status"], "invalid center")
        a["quality"][6] = 0
        a["mask"][6, 10, 10] = True
        self.assertEqual(analyze(a, 0, 1)["status"], "bad center pixels")

    def test_flanks(self):
        a, k = image()
        a["flux"][:7] -= 10 * k
        self.assertFalse(analyze(a, 0, 10)["pass"])
        a["quality"][:3] = 1
        self.assertEqual(analyze(a, 0, 10)["status"], "short baseline")

    def test_field(self):
        a, k = image()
        for dy, dx in [(0, 0), (0, 7), (7, 0), (-7, 0)]:
            a["flux"][6] -= 12 * np.roll(k, (dy, dx), axis=(0, 1))
        q = analyze(a, 0, 10)
        self.assertTrue(q["pass"])
        self.assertGreaterEqual(q["field_hits"], 2)


if __name__ == "__main__":
    unittest.main()
