"""Numerical and independent regression checks for the shadow forecast."""
from dataclasses import replace
import unittest

import numpy as np

from light import upper_median
from measure import datasets
from nested import Recalibrate
from shadow import OFFSETS, ORBIT, PLANET, RADIUS, SPEED, blocked, contact, screens, template
from velocity import Selection, residuals


class Geometry(unittest.TestCase):
    def test_uniform_disk(self):
        x = np.array([-.62, -.2, .07, .35, .63])
        y = np.full_like(x, .55)
        dp, mx = blocked(x, y, RADIUS, (0., 0.))
        np.testing.assert_allclose(dp, RADIUS**2, atol=1e-12)
        np.testing.assert_allclose(mx, x*dp, atol=1e-12)

    def test_angles(self):
        self.assertAlmostEqual(contact(), 54.46358, places=4)
        self.assertLess(contact(RADIUS)+OFFSETS.max()/(ORBIT*SPEED), 80)
        for t in (58., 61., 57.):
            exposure = {58.: 5., 61.: 10., 57.: 2.}[t]
            self.assertEqual(template(np.array([t]), 'TESS', exposure, radius=PLANET)[0], 0.)

    def test_symmetry(self):
        t = np.linspace(-94, 94, 181)
        for band in ['HARPS', 'TESS']:
            sign = -1 if band == 'HARPS' else 1
            shape = screens(t, band, 5.)
            np.testing.assert_allclose(shape[:, :, 0], sign*shape[::-1, :, 1], atol=1e-10)
            refined = screens(t, band, 5., radial=64, order=31)
            frac = np.max(abs(refined-shape))/np.max(abs(refined))
            self.assertLess(frac, .003)

    def test_projection(self):
        for cut in [s.exterior() for s in datasets(True)]:
            responses = screens(cut.t, 'HARPS', cut.raw.exposure).sum(axis=2)
            for i, d in enumerate(OFFSETS):
                mat = np.column_stack([np.ones(len(cut.t)), cut.t, responses[:, i]])
                fit = np.linalg.lstsq(cut.w[:, None]*mat, cut.w*cut.y, rcond=None)[0]
                self.assertAlmostEqual(fit[-1], cut.estimate[i], places=9)
                sim = np.sum(cut.design*(cut.design[:, i, None]*.35), axis=0)/np.sqrt(cut.denom)
                self.assertEqual(i, np.argmax(sim))

    def test_recalibration(self):
        cuts = [s.exterior() for s in datasets(True)]
        rv = Selection(cuts)
        cal = Recalibrate(rv)
        cal.check()
        noise = residuals(cuts, count=3, seed=5011)
        for col in (0, 1, 2):
            trial = [replace(cut, residual=cut.proj @ y[:, col]) for cut, y in zip(cuts, noise)]
            check = Selection(trial)
            values = [cut.residual[:, None] for cut in trial]
            maxscore = np.array([check.observed.max()])
            self.assertAlmostEqual(cal.cyclic(values, maxscore)[0], check.p_cycle[check.winner])
            self.assertAlmostEqual(cal.blocks(values, maxscore)[0], check.p_wild[check.winner])

    def test_binomial(self):
        for n, index in [(11, 9), (12, 9)]:
            upper, p = upper_median(np.arange(n))
            self.assertEqual(upper, index)
            self.assertGreaterEqual(p, .975)


if __name__ == '__main__':
    unittest.main()
