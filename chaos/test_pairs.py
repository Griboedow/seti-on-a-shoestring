"""Numerical and published-result checks without telescope downloads."""
import unittest

import numpy as np

from archive import HERE, read
from inject import signal, tent
from pairs import LAGS, NT, choose, envelopes, normalize, scan_scores, scores, validate
from shape import fold
from survey import coordinates, keys_for, verify_lock


class Numerics(unittest.TestCase):
    def test_long_tent_orbit(self):
        x = tent(2, 20_000, np.random.default_rng(42))
        np.testing.assert_allclose(x[:, 1:], 1 - abs(2*x[:, :-1]-1), atol=1e-9, rtol=0)
        self.assertGreater(np.unique(x[0, -2000:]).size, 1900)
        centered = normalize(x)
        self.assertTrue((fold(centered) > .95).all())
        self.assertTrue((fold(centered[:, ::-1]) < -.95).all())

    def test_delay_and_unknown_phase(self):
        for j, lag in enumerate(LAGS):
            for kind in ("tent", "copied_noise"):
                wave = signal(12, lag, 418, kind)
                val = scores(wave)
                self.assertTrue((val.argmax(axis=1) == j).all())
                self.assertGreater(val[:, j].min(), .18)
                if kind == "tent":
                    self.assertGreater(fold(wave).min(), .75)
                else:
                    self.assertLess(fold(wave).max(), .10)

    def test_amplitude_and_persistent_repeat(self):
        rng = np.random.default_rng(92)
        ref = rng.normal(size=16)
        x = normalize(np.tile(ref, NT//16))
        self.assertLessEqual(scores(x)[1], 1e-9)
        np.testing.assert_allclose(x, normalize(10 + 3*x), atol=1e-12)

    def test_channel_masks(self):
        x = np.full((4, NT, 512), 6, np.float32)
        x[:, ::4, :16] = 8
        x[:, ::2, 16:32] = 8
        x[:, 0, 16:21] = -1
        x[:, ::2, 32:48] = 0
        e = envelopes(x)
        self.assertEqual(e["strict"][1][0, 0], 0)
        a, counts = e["quantized"]
        np.testing.assert_equal(counts[0, :4], [16, 11, 0, 0])
        self.assertTrue(np.isfinite(a[:, 0]).all())
        self.assertTrue(np.isnan(a[:, 1:]).all())

    def test_incomplete_windows_ties_and_off_veto(self):
        windows = np.array([[1., 1.], [2., 2.], [3., np.nan], [np.nan, np.nan]])
        np.testing.assert_equal(scan_scores(windows), [2., np.nan])
        arr = np.zeros((2, 2, 32, 4))
        self.assertEqual(choose(arr), (0, 0))
        arr[:, 0, 1, 2] = .25
        self.assertEqual(validate(arr, (1, 2))["outcome"], "pass")
        arr[:, 1, 1, 2] = .1
        self.assertEqual(validate(arr, (1, 2))["outcome"], "failed")
        arr[:, :, 2:5] = np.nan
        self.assertEqual(validate(arr, (1, 2))["outcome"], "coverage")
        self.assertEqual(validate(arr, (3, 0))["outcome"], "missing cell")


class Snapshot(unittest.TestCase):
    def test_disjoint_files_and_guards(self):
        verify_lock()
        groups = list(coordinates().values())
        self.assertEqual(len(groups), 6)
        a, b = [{k for g in groups for k in keys_for(g, discovery)} for discovery in (True, False)]
        self.assertEqual((len(a), len(b), len(a & b)), (28, 56, 0))
        manifest = read(HERE / "manifest.csv")
        self.assertEqual({r["key"] for r in manifest}, a | b)
        self.assertEqual(len({r["sha256"] for r in manifest}), 84)
        val = read(HERE / "validation.csv")
        self.assertEqual(len(val), 12)
        self.assertEqual(sum(r["outcome"] == "failed" for r in val), 2)
        self.assertTrue(all(r["outcome"] != "pass" for r in val))

    def test_all_trials_and_controls(self):
        trials = read(HERE / "injections.csv")
        self.assertEqual(len(trials), 1536)
        index = {(r["star"], r["tile"], r["model"], r["rms"]):r for r in trials}
        self.assertEqual(len(index), len(trials))
        for row in read(HERE / "sensitivity.csv"):
            subset = [r for (s, _, m, a), r in index.items()
                      if row["star"] in ("all", s) and row["model"] == m and row["rms"] == a]
            self.assertEqual(int(row["trials"]), len(subset))
            for name in ("eligible", "selected", "recovered", "unrelated_pass"):
                self.assertEqual(int(row[name]), sum(int(r[name]) for r in subset))
        shape = read(HERE / "shape_trials.csv")
        self.assertEqual(len(shape), 512)
        for r in shape:
            if float(r["offset"]) == 0 and (r["model"] == "tent" or float(r["rms"]) == 1):
                key = (r["star"], r["tile"], r["model"], r["rms"])
                self.assertEqual(r["pair"], index[key]["recovered"])
        self.assertFalse(any(int(r["both"]) for r in shape if r["model"] == "copied_noise"))


if __name__ == "__main__":
    unittest.main()
