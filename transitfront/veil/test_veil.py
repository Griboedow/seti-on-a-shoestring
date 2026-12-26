"""Independent checks for the fractional-mask and shared-calibration bounds."""
import unittest
import numpy as np
from scipy.optimize import linprog

from continuous import upper
from envelope import coefficients, depth, envelope, flux, loss, physical
from shared import LAMBDA, positive_integral, polynomial


class Masks(unittest.TestCase):
    def test_roundtrip(self):
        delta = np.linspace(0., 4.8, 201)
        np.testing.assert_allclose(depth(loss(delta)), delta, atol=1e-12)

    def test_analytic(self):
        a = np.zeros(4)
        b = np.array([0., 1., 0., 0.])
        x = np.linspace(0., .98, 70)
        lo, hi = envelope(flux(a), flux(b), x)
        # Uniform red and I_blue proportional to mu.
        np.testing.assert_allclose(lo, x**1.5, atol=1.e-6)
        np.testing.assert_allclose(hi, 1.-(1.-x)**1.5, atol=1.e-6)
        np.testing.assert_allclose(upper(a, b, x), 1.-(1.-x)**1.5, atol=1.e-6)

    def test_profiles(self):
        self.assertTrue(physical(np.zeros(4)))
        self.assertFalse(physical(np.array([2., 0., 0., 0.])))
        for law in ('quad', 'four'):
            a = coefficients('Sloanr', law, 4750, 3., 0.)
            b = coefficients('Sloang', law, 4750, 3., 0.)
            fa, fb = flux(a, 128), flux(b, 128)
            rng = np.random.default_rng(8144)
            h = rng.random((300, 128))
            x, y = h @ fa, h @ fb
            lo, hi = envelope(fa, fb, x)
            self.assertTrue(np.all((lo <= y) & (y <= hi)))
            for lam in LAMBDA:
                limit = positive_integral(polynomial(b)-lam*polynomial(a))
                self.assertLessEqual(np.max(y-lam*x), limit+1.e-12)
                self.assertGreaterEqual(np.min(y-lam*x), 1.-lam-limit-1.e-12)

    def test_independent_lp(self):
        a = flux(coefficients('Sloanr', 'four', 5750, 4.5, 0.), 72)
        b = flux(coefficients('Sloang', 'four', 5750, 4.5, 0.), 72)
        for x in (.05, .2, .7, .95):
            lo, hi = envelope(a, b, x)
            for sign, value in [(1., lo), (-1., hi)]:
                result = linprog(sign*b, A_eq=a[None, :], b_eq=[x], bounds=(0, 1))
                self.assertTrue(result.success)
                self.assertAlmostEqual(result.fun*sign, value, places=8)


if __name__ == '__main__':
    unittest.main()
