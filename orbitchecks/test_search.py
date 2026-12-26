"""Small deterministic tests of the block estimators and sign ranks."""
import unittest
import numpy as np

from search import WORDS, parity, timing, rank, equal


class Tests(unittest.TestCase):
    def test_depth_with_gaps(self):
        n = np.arange(4)
        depth = 1.2 + n * .1 - .04 * (-1.)**n
        x = np.tile(depth, (5, 1))
        np.fill_diagonal(x, np.nan)
        np.testing.assert_allclose(parity(x), -.04)

    def test_fixed_timing_projections(self):
        t = np.arange(8)
        for shift, pattern in enumerate(WORDS):
            y = np.stack([pattern + 1.5*t, 5 - pattern])
            np.testing.assert_allclose(timing(y)[shift], [[1., -1.], [1., -1.]])
        for i, h in enumerate((1, 3)):
            y = np.sin(h*t*np.pi/4 + .314) + .13*t
            np.testing.assert_allclose(timing(y[None, :])[:, 1-i], 0, atol=1e-13)

    def test_rank_includes_ties(self):
        self.assertEqual(rank(np.zeros(10)), 1.)
        self.assertEqual(rank(np.ones(9)), 1/512)
        self.assertEqual(rank(np.array([-1., 1.])), .75)

    def test_height_cut(self):
        self.assertTrue(equal([[1., 1.], [2., 2.]]))
        self.assertFalse(equal([[1., 1.], [2., 2.01]]))
        self.assertFalse(equal([[0.], [0.]]))


if __name__ == '__main__':
    unittest.main()
