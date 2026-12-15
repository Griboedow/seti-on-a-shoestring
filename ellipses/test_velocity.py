"""Run from ellipses/ with python -m unittest -v test_velocity."""

import unittest
from dataclasses import replace

import numpy as np

from velocity import (
    GJ,
    K2,
    K2_ALT,
    eclipse_phase,
    relative,
    stellar_shape,
    true_anomaly,
    velocity_kms,
)


class VelocityTests(unittest.TestCase):
    def test_inferior_conjunction_and_sign(self):
        for orbit in (GJ, K2, K2_ALT):
            self.assertAlmostEqual(np.sin(true_anomaly(orbit, orbit.tc) + orbit.w), 1)
            self.assertAlmostEqual(
                relative(orbit, orbit.tc), -orbit.krel * orbit.ecc * np.cos(orbit.w)
            )
            circ = replace(orbit, ecc=0)
            t = orbit.tc + orbit.period * np.arange(5) / 4
            np.testing.assert_allclose(
                relative(circ, t) / circ.krel, [0, 1, 0, -1, 0], atol=2e-9
            )

    def test_receding_planet_axis(self):
        for orbit in (GJ, K2, K2_ALT):
            t = orbit.tc + np.arange(-50, 51) * orbit.period / 17
            nu = true_anomaly(orbit, t)
            # If the positive axis is away from us, the planet has omega_star+pi.
            wp = orbit.w + np.pi
            expected = orbit.krel * (np.cos(nu + wp) + orbit.ecc * np.cos(wp))
            np.testing.assert_allclose(relative(orbit, t), expected, atol=1e-10)
            np.testing.assert_allclose(
                relative(orbit, t + orbit.period), relative(orbit, t), atol=2e-7
            )

    def test_secondary(self):
        self.assertLess(abs(eclipse_phase(GJ) - 0.58759), 0.0001)
        self.assertLess(
            abs(GJ.tc + GJ.period * eclipse_phase(GJ) - 2454874.56934), 0.00026
        )
        self.assertLess(abs(GJ.tc + 2045 * GJ.period - 2460279.78627), 0.00024)
        self.assertGreater(
            abs(eclipse_phase(replace(GJ, omega=GJ.omega + 180)) - 0.58759), 0.17
        )

    def test_frames(self):
        for name, model, o in (
            ("GJ 436 b", "primary", GJ),
            ("K2-18 b", "primary", K2),
            ("K2-18 b", "sarkis", K2_ALT),
        ):
            t = o.tc + o.period * np.linspace(-1, 1, 50)
            rel = velocity_kms(name, t, model)
            planet = velocity_kms(name, t, model, frame="planet")
            star = o.kstar / 1000 * stellar_shape(o, t)
            np.testing.assert_allclose(planet - star, rel, atol=1e-11)
            self.assertTrue(np.isscalar(velocity_kms(name, o.tc, model)))
            # The exact two-body relation, including the small stellar reflex.
            q = o.kstar / (o.krel * 1000 - o.kstar)
            np.testing.assert_allclose(planet * q, -star, atol=1e-12)

    def test_reject_unknown_template(self):
        with self.assertRaises(ValueError):
            velocity_kms("GJ 436 b", GJ.tc, "sarkis")
        with self.assertRaises(ValueError):
            velocity_kms("K2-18 b", K2.tc, frame="topocentric")


if __name__ == "__main__":
    unittest.main()
