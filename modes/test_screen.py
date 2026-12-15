"""Numerical checks with artificial periods only. Run python -m unittest here."""
import unittest

import numpy as np

from screen import C, candidate_pairs, compare, geometry, quartets, viable


class Numerics(unittest.TestCase):
    def test_precision_floor(self):
        # For a fixed upper frequency of 22/d the optimum endpoint ratio
        # solves x^4 + 2 x = 1. This is the best case at the 0.01/T floor.
        x = .47462661756260555
        f = np.array([22., 19., 13., 22 * x, 21.999, 44., 4.])
        a = np.array([100., 90., 80., 70., 60., 55., 50.])
        for n in (1, 2):
            (p, e), = quartets(f, a, .01, n)
            speed_error = geometry(p[None], e[None])[1][0]
            self.assertAlmostEqual(speed_error, 23.34079558 / n, places=6)
            ok = viable(np.array([1]), p[None], e[None])[0][0]
            self.assertEqual(ok, n == 2)

    def test_sign_shape_and_covariance(self):
        periods = np.array([[4100., 4400., 7500., 8600.]])
        errors = np.array([[.15, .12, .09, .1]])
        a = geometry(periods * np.exp(100 / C) + 35, errors)
        b = geometry(periods, errors)
        ok, chi, dv, _ = compare(a, b)
        self.assertTrue(ok[0])
        self.assertLess(chi[0], 1e-14)
        self.assertAlmostEqual(dv[0], 100)
        self.assertAlmostEqual(compare(b, a)[2][0], -100)
        step = np.eye(4) * .001
        hi, lo = (geometry(periods + dx, errors)[2] for dx in (step, -step))
        deriv = (hi - lo).T * errors / .002
        np.testing.assert_allclose(deriv @ deriv.T, b[3][0], rtol=1e-7)

    def test_pair_index_against_all_pairs(self):
        rng = np.random.default_rng(99)
        p = np.array([4000., 4582., 8010., 9000.]) + rng.normal(size=(90, 4))
        e = np.tile([.15, .45, .45, .15], (len(p), 1))
        q = geometry(p, e)
        i, j = np.triu_indices(len(p), k=1)
        ok = compare([a[i] for a in q], [a[j] for a in q])[0]
        self.assertGreater(ok.sum(), 0)
        got = candidate_pairs(q)
        self.assertEqual(set(zip(got[0], got[1])), set(zip(i[ok], j[ok])))
