"""Offline checks with synthetic optical dips and infrared flashes."""

import unittest

import numpy as np
import pandas as pd

from measure import TICKS, analyze_one, evaluate, score, source, ticks
from schedule import anchors, pair


def toy(pulse, shift=0):
    tc = np.array([2.0, 5.1, 10.3])
    ir = np.arange(0.0, 14.0, 0.1) + 55900
    opt = np.arange(0.0, 14.0, 0.005) + 55900

    def g(t):
        return np.exp(
            -4 * np.log(2) * ((t[None, :] - (55900 + tc[:, None])) / 0.20) ** 2
        ).sum(axis=0)

    pairs = pd.DataFrame(
        pair(ir - 0.005, ir + 0.005, opt),
        columns=["hmjd", "ir36", "ir45", "opt36", "opt45"],
    )
    l, r = anchors(pairs.hmjd.to_numpy())
    pairs["anchor"] = l & r
    optical = pd.DataFrame(
        {"tick": ticks(opt), "mag_r": 14 - 2.5 * np.log10(1 - 0.12 * g(opt))}
    )
    irac = pd.concat(
        [
            pd.DataFrame(
                {
                    "tick": ticks(t),
                    f"mag_i{i}": 11 - 2.5 * np.log10(1 + a * g(t - shift)),
                    f"flag_i{i}": 1,
                }
            )
            for i, (t, a) in enumerate(zip([ir - 0.005, ir + 0.005], pulse), start=1)
        ]
    )
    return source(pairs, optical, irac)


class Checks(unittest.TestCase):
    def setUp(self):
        ref = toy((0, 0))
        self.quiet = {k: ref for k in range(5)}

    def test_return(self):
        s = toy((0.06, 0.07))
        r, e, _ = analyze_one("a", s, self.quiet, False)
        self.assertTrue(r["rank_gate"])
        self.assertEqual(r["n_pass"], 3)
        np.testing.assert_allclose(
            [i["hmjd"] for i in e], [55902.0, 55905.1, 55910.3], rtol=0, atol=1.0e-6
        )
        self.assertAlmostEqual(r["score"], 0.06, delta=0.0002)

    def test_veto(self):
        for pulse, shift in [
            ((0.05, 0.00), 0),
            ((-0.03, -0.01), 0),
            ((0.05, 0.05), 0.5),
        ]:
            s = toy(pulse, shift)
            r, _, _ = analyze_one("a", s, self.quiet, False)
            self.assertFalse(r["gate"])
        s = toy((0.05, 0.05))
        r, _, _ = analyze_one("a", s, {k: s for k in range(8)}, False)
        self.assertFalse(r["gate"])
        u, _ = score(np.array([[-0.01, -0.01]]), np.array([[-0.10, -0.14]]))
        self.assertLess(u[0], 0)

    def test_injections(self):
        flat = toy((0, 0))
        r, e, rec = analyze_one("a", flat, self.quiet)
        self.assertEqual(len(e), 3)
        self.assertFalse(r["gate"])
        self.assertEqual([x["rank_gate"] for x in rec], [False, True, True, True])

    def test_rotation(self):
        t = np.arange(60) * TICKS
        u = np.zeros(len(t))
        u[[5, 15, 28]] = 0.03
        a = evaluate(t, u, np.array([5, 15, 28]))
        self.assertEqual(a["rank"], 1 / 60)
        self.assertTrue(a["rank_gate"])
        b = evaluate(t, u + 1, np.array([5]))
        self.assertFalse(b["gate"])
        c = evaluate(t, np.full(60, 0.03), np.array([5, 15, 28]))
        self.assertEqual(c["rank"], 1)

    def test_unique_pairs(self):
        t = 55900.0 + np.array([0.0, 0.001, 0.002, 0.003, 0.004])
        p = pair(t, t + 0.001, t)
        self.assertEqual(len(p), 5)
        self.assertEqual(len(np.unique(p[:, 1])), 5)
        self.assertEqual(len(np.unique(p[:, 2])), 5)


if __name__ == "__main__":
    unittest.main()
