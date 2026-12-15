"""Numerical and split checks, using synthetic data only."""
from itertools import product
import unittest

from search import OLD, NEW, assignment_test, tile_series
from clock_bank import H, N, scores, window_scores
from recovery import PLACEMENTS, error, waveform
import numpy as np


class Bank(unittest.TestCase):
    def test_grid(self):
        self.assertEqual((H[0], H[-1]), (6, 64))
        self.assertLessEqual(np.diff(H).max(), .2500001)
        self.assertLessEqual(np.diff(-N / (2 * H)).max(), .2500001)
        self.assertTrue(set(NEW).isdisjoint(set(OLD) | set(range(20, 381, 24))))

    def test_fractional_coefficients(self):
        x = np.random.default_rng(42).standard_normal(2048)
        grid = window_scores(x)
        for i in [0, 3, 104, 427, 731, len(H)-1]:
            h = H[i]
            phase = np.exp(-1j*np.pi*np.arange(N)/h)
            def prod(lag):
                return x[:N] * np.interp(np.arange(N) + lag, np.arange(len(x)), x)
            def coefficient(lag):
                y = prod(lag)
                return abs(np.mean((y - y.mean()) * phase))
            expected = min(coefficient(h) - (coefficient(h+2)+coefficient(h-2))/2,
                           prod(h).mean() - max(0, prod(2*h).mean()))
            self.assertAlmostEqual(grid[i], expected, places=6)

    def test_no_channel_wrap(self):
        x = np.random.default_rng(29).integers(60, 127, size=(4, 2048, 512), dtype=np.uint8)
        a = tile_series(x)
        x[:, :, 0] = 100
        b = tile_series(x)
        self.assertTrue(np.array_equal(a[1:], b[1:]))
        self.assertFalse(np.array_equal(a[0], b[0]))
        x[:, :, -1] = 100
        c = tile_series(x)
        self.assertTrue(np.array_equal(c[:-1], b[:-1]))
        self.assertFalse(np.array_equal(c[-1], b[-1]))

    def test_missing_and_pairs(self):
        rng = np.random.default_rng(41)
        z = rng.normal(size=(4, 64, 16))
        x = np.repeat(z, 2, axis=1).reshape(4, 2048)
        x[0] = np.nan
        result = scores(x)
        self.assertAlmostEqual(H[np.argmax(result)], 16, delta=.25)
        x[1] = np.nan
        self.assertTrue(np.isnan(scores(x)).all())

    def test_label_count(self):
        q = np.random.default_rng(2).integers(-4, 4, (3, 8))
        rows = [dict(star=i, swap=j, quality=q[i, j]) for i in range(3) for j in range(8)]
        brute = sum(max(v) >= max(q[:, 0]) for v in product(*q))
        self.assertEqual(assignment_test(rows)["as_large"], brute)

    def test_fractional_integration(self):
        for tile, h in PLACEMENTS:
            x = waveform(4, h, "tent", [4263, tile])
            best = scores(x).argmax()
            self.assertLessEqual(error(h)[best], .5)

    def test_copy_and_no_copy(self):
        copied = waveform(4, 17.45, "copied_noise", 73)
        independent = waveform(4, 17.45, "unpaired", 73)
        self.assertGreater(scores(copied).max(), .09)
        self.assertLess(scores(independent).max(), .04)


if __name__ == "__main__":
    unittest.main()
