"""Synthetic cases with no catalogue, ephemeris download or real sky coordinates."""
import unittest
from types import SimpleNamespace

import numpy as np

from inject import bandwidth, check
from screen import assignments, nearest, options


class Doublet(unittest.TestCase):
    def setUp(self):
        # Exact binary factors and nominal frequency for the half-open bin edges.
        self.f0 = 1_572_864_000.
        self.r = SimpleNamespace(B=1 + 2.**-14, G=1.,
                                 dB=-.07/self.f0, dG=-.13/self.f0)
        self.f = self.f0*np.array([self.r.B, self.r.G])
        self.d = np.array([-.07, -.13])

    def test_spacing(self):
        shift = np.array([-15375., -15., 0., 15., 15374., 15375.])
        f = np.r_[self.f[0], self.f[1]+shift]
        d = np.r_[self.d[0], np.full(len(shift), self.d[1])]
        _, b, g = options(self.r, f, d, np.full(len(d), 35.))
        i, j, delta, bins = assignments(self.r, f, b, g)
        np.testing.assert_array_equal(i, 0)
        np.testing.assert_array_equal(j, np.arange(1, len(shift)))
        np.testing.assert_array_equal(delta, shift[:-1])
        np.testing.assert_array_equal(bins, [-512, 0, 0, 1, 512])

    def test_direction(self):
        for line in self.f:
            for offset in [-601., -600., 0., 600., 601.]:
                result = check(self.r, self.f, self.d, np.array([line+offset]))
                self.assertEqual(result, (True, abs(offset) > 600))
        self.assertTrue(np.all(np.isinf(nearest([], self.f))))

    def test_orientation(self):
        for d in (-self.d, self.d[::-1]):
            self.assertEqual(check(self.r, self.f, d, self.f+1000.), (False, False))
        self.assertEqual(check(self.r, self.f, self.d, self.f+1000.), (True, True))

    def test_geometry(self):
        self.assertGreater(bandwidth(self.r), 649e6)
        self.r.B = 1+1e-6
        self.assertEqual(bandwidth(self.r), 0.)
        self.r.B, self.r.dB, self.r.dG = 1+2.**-14, 1e-12, 1e-12
        self.assertEqual(bandwidth(self.r), 0.)


if __name__ == "__main__":
    unittest.main()
