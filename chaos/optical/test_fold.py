"""Numerical, selection and published-snapshot checks. No network access."""
import unittest
import numpy as np
import pandas as pd
from fold import BLOCK, HERE, MIN_BLOCKS, Visit, choose, scan, visits
from recovery import integrate, orbit, selection


class Numerics(unittest.TestCase):
    def test_long_orbit(self):
        x, signs = orbit(20000, np.random.default_rng(16))
        np.testing.assert_allclose(x[1:], signs*(1-2*np.abs(x[:-1])), atol=4e-16, rtol=0)
        self.assertGreater(np.unique(x[-2000:]).size, 1900)
        self.assertTrue(np.all(np.abs(x) <= 1))

    def test_fractional_exposure_and_gap(self):
        x = np.array([1.0, -0.5, 0.25, 0.5])
        starts = np.array([0.25, 1.25, 4.25])
        np.testing.assert_allclose(integrate(x, 2, starts), [1.0, 0.625, 0.25])

    def test_no_pair_crosses_a_gap(self):
        cad = np.delete(np.arange((MIN_BLOCKS+1)*BLOCK), 5)
        visit = Visit(cad, np.ones((3, len(cad))), 1)
        phase, idx = next(visit.indices(1))
        self.assertEqual(phase, 0)
        self.assertEqual(len(idx), MIN_BLOCKS)
        self.assertEqual(cad[idx].min(), BLOCK)
        self.assertTrue(np.all(np.diff(cad[idx].ravel()) == 1))

    def test_fold_and_background_veto(self):
        rng = np.random.default_rng(719)
        x, _ = orbit(8192, rng)
        v = Visit(np.arange(len(x)), np.stack([x, x, rng.normal(size=len(x))]), 1.0)
        rows = scan(v, [1])
        self.assertEqual(choose(rows, "forward")["status"], "pass")
        self.assertEqual(choose(rows, "reverse")["status"], "weak")
        v.values[2] = x
        self.assertEqual(choose(scan(v, [1]), "forward")["status"], "veto")
        v.crowd = 0.79
        self.assertEqual(scan(v), [])

    def test_frozen_duration_and_tie_break(self):
        base = dict(direction="forward", pdc_plus=0.5, sap_plus=0.5, bg_delta=0.0)
        rows = [dict(**base, m=m, score=s, phase=p)
                for m, s, p in [(8, 0.30, 2), (4, 0.30, 1), (4, 0.30, 0), (1, 0.10, 0)]]
        best = choose(rows, "forward")
        self.assertEqual((best["m"], best["phase"]), (4, 0))
        self.assertEqual(choose(rows, "forward", 1)["status"], "weak")


class Snapshot(unittest.TestCase):
    def test_disjoint_sectors_and_predictions(self):
        a, b = visits()
        for direction, n in (("forward", 178), ("reverse", 170)):
            tables = []
            for f, meta in (("forecasts", a), ("validation", b)):
                df = pd.read_csv(HERE / (f+".csv"))
                df = df[df.direction == direction].set_index("TICID").sort_index()
                self.assertEqual(len(df), 248)
                self.assertTrue(df.sector.equals(meta.sector))
                tables.append(df)
            forecast, validation = tables
            self.assertTrue(forecast.m.equals(validation.forecast_m))
            keep = validation.score.notna()
            self.assertEqual(keep.sum(), n)
            self.assertTrue(forecast.m[keep].equals(validation.m[keep]))
            self.assertFalse(validation.repeated.any())
            self.assertEqual(forecast.status.eq("weak").sum(), 227)

    def test_recovery(self):
        df = pd.read_csv(HERE / "recovery.csv")
        self.assertEqual(len(df), 432)
        self.assertEqual(set(df.TICID), set(selection()))
        self.assertFalse(df.duplicated(["TICID", "m", "ppm", "mode"]).any())
        both = df.a_status.eq("pass") & df.b_status.eq("pass")
        self.assertTrue(df.recovered.equals(both & df.m.eq(df.forecast_m)))
        self.assertFalse(both[df["mode"].eq("shuffled")].any())
        self.assertFalse(df.recovered[df.ppm <= 500].any())
        strong = df[df.ppm == 2000]
        for mode, counts in [("random_phase", [0, 10, 5]), ("aligned", [7, 11, 5]),
                             ("longer", [0, 8, 4])]:
            runs = strong[strong["mode"] == mode]
            self.assertEqual(runs.groupby("m").recovered.sum().tolist(), counts)


if __name__ == "__main__":
    unittest.main()
