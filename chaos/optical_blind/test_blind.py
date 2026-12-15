"""Numerical checks and reproducibility audits with no network calls."""
import json
import unittest
import numpy as np
import pandas as pd

from data import HERE, Visit, visits
from detector import (BLOCK, TOL, acquire, clock, fit, gain, levels, ranks,
                      surrogates, validate)
from inject import TRIALS, integrate, levels as generate, selection, simulate


class Numerics(unittest.TestCase):
    def test_inverse_orbits(self):
        for law, edges in (("skew", [0.0, 0.37, 1.0]),
                           ("zigzag", [0.0, 0.21, 0.73, 1.0])):
            x = np.abs(generate(10000, law, np.random.default_rng(132)))
            self.assertGreater(np.unique(x[-2000:]).size, 1900)
            pieces = np.searchsorted(edges, x[:-1])-1
            start = np.array(edges)[pieces]
            mapped = (x[:-1]-start)/np.diff(edges)[pieces]
            if law == "zigzag":
                mapped = np.where(pieces == 1, 1-mapped, mapped)
            np.testing.assert_allclose(mapped, x[1:], atol=2e-15, rtol=0)

    def test_exposure_integral(self):
        x = np.array([1.0, -0.5, 0.25, 0.5])
        edges = np.array([-0.25, 1.75, 3.75, 5.75, 7.75])
        actual = integrate(x, edges, np.array([0, 1, 4]))
        np.testing.assert_allclose(actual, [1.0, 0.625, 0.25])

    def test_gap_removes_block(self):
        cad = np.delete(np.arange(BLOCK*4*12), 21)
        visit = Visit(cad, np.ones((3, len(cad))), 1)
        y = levels(visit, dict(period=4.0, phase=0.0))
        self.assertEqual(y.shape, (3, 11, BLOCK))
        self.assertIsNone(clock(visit))
        visit.crowd = 0.7
        self.assertEqual(acquire(visit)[0]["status"], "crowded")

    def test_blind_clock(self):
        rng = np.random.default_rng(711)
        cad = np.delete(np.arange(16000), np.arange(6000, 6500))
        visit = Visit(cad, 1.0+rng.normal(0, 1e-5, size=(3, len(cad))), 1.0)
        for law in ("skew", "zigzag"):
            obs, true_period = simulate(visit, 55511, 0, law, 10000, "steady")
            estimate = clock(obs)
            self.assertTrue(estimate["clock_ok"])
            self.assertLess(abs(estimate["period"]/true_period-1), 0.0005)

    def test_nonlinear_transfer(self):
        rng = np.random.default_rng(7112)
        train, test = [np.abs(generate(64*64, "skew", rng)).reshape(64, 64)
                       for _ in range(2)]
        fitted = fit(train)
        self.assertGreater(gain(fitted, test), 0.4)
        self.assertLess(gain(fitted, rng.permutation(test.ravel()).reshape(test.shape)), 0.0)

    def test_surrogate_distribution(self):
        rng = np.random.default_rng(239)
        u = ranks(rng.normal(size=(3, 8, 64)), "magnitude")[0]
        sims, errors = surrogates(u, rng)
        self.assertEqual(len(sims), 19)
        for sim in sims:
            np.testing.assert_array_equal(np.sort(sim, axis=1), np.sort(u, axis=1))
        self.assertTrue(np.all(np.isfinite(errors)))
        self.assertFalse(validate({}, None, None, [123])["passed"])


class Snapshot(unittest.TestCase):
    def test_visit_split(self):
        a, b = visits()
        old = pd.read_csv(HERE.parent / "optical" / "validation.csv")
        old = old[old.direction == "forward"].set_index("TICID").sector
        self.assertTrue((b.sector > old.loc[b.index]).all())
        self.assertEqual((a.sector > old.loc[a.index]).sum(), 56)
        saved = json.loads((HERE / "models.json").read_text(encoding="utf-8"))
        df = pd.read_csv(HERE / "validate.csv").set_index("TICID")
        self.assertEqual(len(df), 93)
        self.assertEqual(df.status.eq("usable").sum(), 70)
        self.assertEqual(df.surrogate_ge.eq(0).sum(), 6)
        self.assertFalse(df.passed.any())
        for tic, row in df.iterrows():
            summary, fitted = saved[str(tic)]
            self.assertEqual(summary["sector"], a.loc[tic].sector)
            self.assertEqual(row.sector, b.loc[tic].sector)
            if fitted is None:
                self.assertEqual(row.status, "no_forecast")
            else:
                self.assertAlmostEqual(summary["period"]/row.period_a, 1.0, places=8)
                self.assertEqual(summary["form"], row.form)
            if row.status == "usable":
                self.assertEqual(row.passed, row.matched and row.gains_ok and row.surrogate_ge == 0)

    def test_injection_labels(self):
        df = pd.read_csv(HERE / "recovery.csv")
        self.assertEqual(set(df.TICID), set(selection(*visits())))
        self.assertEqual(len(df), 24*len(TRIALS))
        self.assertFalse(df.duplicated(["TICID", "law", "peak_ppm", "mode"]).any())
        expected = ((df.estimate_a/df.truth_a-1).abs() <= TOL) & (
                    (df.estimate_b/df.truth_b-1).abs() <= TOL)
        self.assertTrue(expected.equals(df.correct_clock))
        self.assertTrue(df.recovered.equals(df.passed & expected))
        controls = df["mode"].eq("shuffle") | df.law.eq("periodic")
        self.assertEqual(df.loc[controls, "matched"].sum(), 67)
        self.assertFalse(df.loc[controls, "passed"].any())
        steady = df.loc[~controls & df["mode"].eq("steady")]
        self.assertEqual(steady.groupby("peak_ppm").recovered.sum().tolist(), [1, 16, 31])
        self.assertEqual(df.loc[df["mode"].eq("drift"), "recovered"].sum(), 28)


if __name__ == "__main__":
    unittest.main()
