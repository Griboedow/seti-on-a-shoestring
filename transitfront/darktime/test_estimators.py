"""Numerical checks of the clock and uncertainty calculations."""
import unittest
import numpy as np
from diagnostics import profile
from search import box, jackknife


class Checks(unittest.TestCase):
    def test_jackknife(self):
        rng = np.random.default_rng(42)
        y = rng.normal(size=430)
        group = np.arange(len(y))//14
        w = rng.uniform(.25, 2, len(y))
        masks = rng.integers(4, size=len(y)) == np.arange(4)[:, None]
        n, _, _, err = jackknife(y, w, masks, group)
        chk = []
        for g in np.unique(group):
            a, b, c, d = [np.average(y, weights=w*m*(group != g)) for m in masks]
            chk.append([a-(b+c)/2, d-(b+c)/2])
        np.testing.assert_allclose(err, np.std(chk, axis=0)*np.sqrt(n-1))

    def test_ephemeris(self):
        rng = np.random.default_rng(71)
        t = rng.uniform(0, 2500, 5000)
        p = 2.45
        y = (abs((t/p+.5) % 1-.5) > .078125).astype(float)
        clock = box(t, y, np.ones_like(y), p*1.00005)
        self.assertLess(abs(clock['p']/p-1), .00001)
        self.assertLess(abs((clock['t0']/p+.5) % 1-.5), .01)
        self.assertAlmostEqual(clock['half'], .078125)

    def test_curve(self):
        x = np.linspace(-.75, .75, 1200)
        h = np.full_like(x, .015)
        pulse = np.clip((np.minimum(x+h, .18)-np.maximum(x-h, -.18))/(2*h), 0., 1.)
        y = 31 + 2*x + .25*(x*x+h*h/3)+.123*pulse
        result = profile(x, h, y, np.ones_like(x), np.arange(len(x)) % 50)
        self.assertAlmostEqual(result['bump'], .123)
        self.assertAlmostEqual(result['quadratic'], .25)


if __name__ == '__main__':
    unittest.main()
