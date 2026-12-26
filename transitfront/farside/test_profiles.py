"""Numerical cross-checks of eclipse geometry, color assignment and survey simulation."""
import unittest
from types import SimpleNamespace
import numpy as np
from model import Series, Trials, distance
from photospheres import disk, physical
from population import blocked_fraction, select, simplex
from validate import color, coupled, later


class Checks(unittest.TestCase):
    def test_overlap(self):
        for ratio in [.5, .75, 1., 1.5, 2.]:
            p = np.linspace(0., .08, 130)
            d = (1+ratio)*np.sqrt(.2**2+(p/.04)**2*(1-.2**2))
            model, _ = disk(p, ratio, .2, .04, 0., 192)
            np.testing.assert_allclose(model, blocked_fraction(d, ratio), atol=1e-4)

    def test_simplex(self):
        rng = np.random.default_rng(59)
        x, y = rng.normal(size=(11, 6)), rng.normal(size=(11, 7))
        for amplitude in (.25, 2., 12.):
            flux = rng.normal(size=11)*amplitude
            _, p, q = simplex(x, y, flux)
            for i in range(x.shape[1]):
                for j in range(y.shape[1]):
                    best = physical(np.column_stack([x[:, i], y[:, j]]), flux)
                    np.testing.assert_allclose(best, [p[i, j], q[i, j]], atol=1e-9)

    def test_prediction(self):
        r = SimpleNamespace(phase=.44, w1=.016, w2=.024, lag=.69,
                            d1=.4, d2=.14, e1=.042, e2=.12, id='OGLE-SMC-ECL-00001')
        rng = np.random.default_rng(49)
        t = 2450000.+np.arange(1800)
        p = rng.random(len(t))
        blank = Series(t, p, np.ones_like(t), np.full_like(t, .01))
        x, _ = blank.design(r.phase, r.w1, r.w2, r.lag)
        I = x @ [r.d1, r.d2, r.e1, r.e2]
        V = x @ [.50, .09, .09*.30, .50*.30]
        np.testing.assert_allclose(coupled(x, r, True) @ [.50, .09], V, atol=1e-10)
        self.assertTrue(later(blank, r, I)['i_pass'])
        self.assertTrue(color(blank, r, V)['v_pass'])
        self.assertFalse(color(blank, r, coupled(x, r, False) @ [.50, .09])['v_pass'])
        grid = Trials(blank, r.phase, r.w1, r.w2)
        chosen = grid.choose(I)
        batch = select(grid, I[:, None])[0]
        self.assertAlmostEqual(chosen['lag'], batch[0])
        self.assertLess(distance(chosen['lag']-r.lag), .01)


if __name__ == '__main__':
    unittest.main()
