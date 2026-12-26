"""Small deterministic geometry and resampling checks. Run with python twice/test_windows.py."""
import unittest

import numpy as np
from binary import analytic_test, axes, predict
from search import GRID, discovery, group_median, instability, nightly, size_cut, summary, windows


class Checks(unittest.TestCase):
    def test_spheres(self):
        self.assertTrue(analytic_test())

    def test_equal_bodies(self):
        phase = np.linspace(0, .5, 463)
        params = [.07, 0, .45, .48, .48, .8, .8, 1.]
        np.testing.assert_allclose(predict(phase, params), predict(phase+.5, params), atol=1e-8)
        a, b, c = axes(.7, .8)
        self.assertTrue(a > b > c > 0)

    def test_medians_with_zero_weights(self):
        x = np.array([[2, .5], [6, .3], [54, .7], [74, .4], [91, .9]])
        blocks = np.arange(4)
        counts = np.random.default_rng(763).integers(0, 4, size=(100, 4))
        counts[0] = 0
        pred = group_median(x, blocks, counts)
        for k, row in enumerate(counts):
            a = np.repeat(x[:, 1], row[x[:, 0].astype(int)//30])
            if len(a):
                self.assertAlmostEqual(pred[k], np.median(a))
            else:
                self.assertTrue(np.isnan(pred[k]))
        self.assertEqual(instability(np.array([1., np.nan, -1.])), .75)

    def test_scan_and_injected_windows(self):
        phase = GRID[88]
        p = np.repeat([0., .5, 1/6, 1/3, 2/3, 5/6], 4)
        x = np.column_stack([np.arange(len(p)), p, np.repeat([.4, .65, 1., 1., 1., 1.], 4)])
        self.assertEqual(discovery(x), phase)
        expected = summary(windows(x, phase))
        self.assertAlmostEqual(expected['f0'], -.05)
        for shared in (True, False):
            add = .25
            mock = x.copy()
            mock[~np.isin(p, [0., .5] if shared else [0.]), 2] += add
            self.assertAlmostEqual(summary(windows(mock, phase))['f3'], size_cut(expected, add, shared)[0])
        x = np.vstack([x, [0., 0., .8]])
        self.assertAlmostEqual(nightly(x)[0, 1], .6)


if __name__ == '__main__':
    unittest.main()
