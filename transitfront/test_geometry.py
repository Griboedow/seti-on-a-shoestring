"""Small independent checks on the geometrical estimators."""
import unittest
from types import SimpleNamespace
import numpy as np

from lagrange import search as k2
from shutter import search as ogle
from gain import search as kmt


class GeometryTests(unittest.TestCase):
    def test_linear_baseline(self):
        time = np.arange(-2, 2.01, .1)
        use, w, response = k2.measure(time, 0, 1, .1)
        self.assertAlmostEqual(w @ (1 + .2*time[use]), 0.)
        self.assertAlmostEqual(response, 1.)

    def test_complementary(self):
        x = np.arange(10.)
        self.assertAlmostEqual(k2.area(np.column_stack([x, 10-x])), 1.)
        self.assertAlmostEqual(k2.area(np.column_stack([x, x])), -1.)
        self.assertEqual(k2.area(np.ones((10, 2))), 0.)

    def test_shutter(self):
        x = np.array([[[.4, .005, 12], [1., .003, 32], [1., .003, 32]]]*2)
        y = ogle.inject(x, .2, False)
        z = ogle.inject(x, .2, True)
        self.assertAlmostEqual(ogle.metrics(y)['h'], .2)
        self.assertTrue(ogle.test(ogle.metrics(y), y, y)['joint'])
        self.assertFalse(ogle.test(ogle.metrics(z), z, z)['joint'])

    def test_night_votes(self):
        z = np.linspace(-.13, -.03, 100)
        event = SimpleNamespace(u=.12)
        e = np.full(len(z), .01)
        night = (('C', 60400), z, np.full(len(z), 17.), e)
        keys, grid = kmt.night_scores(event, [night]*2, injection=(.375, .1, 1.))
        self.assertEqual(len(keys), 1)
        self.assertGreater(grid[0, 15], 3.9)
        self.assertLess(grid[0, 35], 0.)

    def test_angle_times(self):
        n = np.arange(-16, 17)
        z = np.tan(n/kmt.FREQUENCY)
        self.assertTrue(kmt.illumination(kmt.FREQUENCY*np.arctan(z), 0).all())
        self.assertGreater(z[-1]-z[-2], z[17]-z[16])
        x = np.empty((0, len(kmt.PHASE)))
        self.assertEqual(kmt.choose(x)['origin'], -1)
        self.assertFalse(kmt.validate([], x, 0, 110)['passed'])


if __name__ == '__main__':
    unittest.main()
