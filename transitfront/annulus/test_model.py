"""Checks of the lens geometry, noise ranks and measurement code."""
from itertools import product
import unittest

import numpy as np
import pandas as pd

from model import CENTER, EDGES, Measures, calibrate, choose, excess, radius, upper_rank
from recovery import correct, disk_loss


class Checks(unittest.TestCase):
    def test_radius(self):
        z = np.linspace(.3, 20, 200)
        for u0 in (.005, .08, .2):
            r = radius(u0, z)
            u = u0*np.hypot(1., z)
            np.testing.assert_allclose(1/r-r, u)
            np.testing.assert_allclose(1/(1/r**4-1), .5*excess(u))
            self.assertTrue(np.all(r < 1))

    def test_signed_contrasts(self):
        rng = np.random.default_rng(42)
        for n in range(1, 13):
            v = rng.integers(-5, 6, n)/8
            brute = np.mean(np.array(list(product([-1, 1], repeat=n))) @ v >= v.sum())
            self.assertAlmostEqual(upper_rank(v, 42), brute)

    def test_blending(self):
        z = np.linspace(.25, 30, 2000)
        x = excess(.1*np.hypot(1., z))
        occ = (z > 4) & (z < 5)
        for base in (-12., 0., 300.):
            f = base+2.7*x*(1-.5*occ)
            info, (keep, d, _) = calibrate(z, f, np.ones_like(z), .1, False)
            self.assertAlmostEqual(info['s'], 2.7)
            np.testing.assert_allclose(d, .5*occ[keep], atol=1e-10)

    def test_disk(self):
        z = np.linspace(2.175, 7.725, 421)
        tiny = disk_loss(z, .05, size=1e-8)
        expect = (z >= EDGES[:, 0, None]) & (z <= EDGES[:, 1, None])
        away = np.min(abs(z[:, None]-EDGES.ravel()), axis=1) > 1e-7
        np.testing.assert_allclose(tiny[:, away], .5*expect[:, away], atol=1e-8)
        x = disk_loss(z, .05)
        y = disk_loss(z, .05, order=64)
        print('Uniform disk max absolute change in D', np.max(abs(x-y)))
        self.assertLess(np.max(abs(x-y)), .01)

    def test_measures(self):
        z = np.linspace(2.175, 7.725, 1500)
        k = 18
        day = (z*10).astype(int)
        dip = abs(z-CENTER[k]) <= .30
        table = pd.DataFrame(dict(z=z, d=.5*dip, day=day, sigma=.1,
                                  site=np.where(day % 2, 'S', 'A')))
        obj = Measures(table, 'pre')
        out = obj.measure()
        self.assertTrue(out[2][0, k])
        self.assertTrue(correct(choose(out)[0], k))
        np.testing.assert_allclose(out[0][0, k], [0., .5, 0.])


if __name__ == '__main__':
    unittest.main()
