"""Numerical checks independent of the residual projection used by the search."""
import unittest
import numpy as np
from scipy.special import j1
from scan import BANDS, CAPS, Scan, ranks
from physics import check, visibility, signal
from train import model


class TestMethod(unittest.TestCase):
    def setUp(self):
        self.spec = model()
        self.samples = [Scan(b, self.spec) for b in BANDS]

    def test_integration(self):
        p = np.linspace(0., 1., 400)
        h = 2.e-6
        derivative = (self.spec.raw(p+h)-self.spec.raw(p-h))/(4*np.pi*h)
        np.testing.assert_allclose(derivative, self.spec.vrad[0]-self.spec.velocity(p), atol=1e-6)

    def test_gains(self):
        for s in self.samples:
            for k, q in enumerate(CAPS):
                x = np.minimum(s.x, q)
                fitted, coef = s.fit(x)
                self.assertGreater(min(coef[-1], s.ordinary[-1]), 0.)
                gain = np.sum((s.w*s.resid)**2)-np.sum((s.w*(s.y-fitted))**2)
                self.assertAlmostEqual(gain, s.gains(s.y)[k], places=7)
                clean = s.mean+s.ordinary[-1]*(x-s.x)
                self.assertEqual(np.argmax(s.gains(clean)), k)
                self.assertGreater(s.gains(clean)[k], 0.)

    def test_angular_response(self):
        check(self.samples, CAPS)
        z = np.linspace(.02, 3.8, 201)
        np.testing.assert_allclose(visibility(z, np.zeros_like(z), 0., 32), 2*j1(z)/z, atol=1.e-12)
        for s in self.samples:
            np.testing.assert_allclose(signal(s, 1., 1.38, .15), s.x, atol=1.e-5)

    def test_ties(self):
        self.assertAlmostEqual(ranks([1, 2, 2, 3], 2), 4/5)


if __name__ == '__main__':
    unittest.main()
