"""Regression and invariance checks for the timing search and photometric audit."""

import numpy as np
import pandas as pd

from controls import random_phases, standardized
from remeasure import trap
from search import ROOT, TOP, Windows


def unit():
    n = np.arange(80)
    baseline = 12.0 + 0.031 * n
    y = baseline + 8.0 * (abs(n - 40) <= 1)
    frame = pd.DataFrame(
        {"N": n, "tn": 2.2 * n, "oc": y, "sigma": np.ones(len(n)), "Out": 0}
    )
    w = Windows(frame)
    z = w.score(details=True).set_index("N").loc[40]
    assert np.isclose(z.amplitude, 8) and np.isclose(z.error, np.sqrt(1 / 3 + 1 / 20))
    assert np.isclose(z.q_return, 0, atol=1.0e-9) and z.score > 12
    assert np.allclose(w.score(), w.score((y + 1.25 * n - 17)[:, None]))
    flipped = w.score((-y)[:, None])
    assert np.allclose(w.score(), -flipped)
    permanent = baseline + 8 * (n >= 39)
    assert w.score(permanent[:, None])[w.centers == 40].item() == 0
    missing = Windows(frame[frame.N != 42])
    assert 40 not in missing.centers
    sim = random_phases(w, np.random.default_rng(42), 10)
    assert np.allclose(
        np.sort(sim / w.e[:, None], axis=0), np.sort(standardized(w))[:, None]
    )
    t = np.linspace(-260, 260, 3001)
    v = trap(t, 135, 0.19)
    assert np.allclose(v, v[::-1]) and np.isclose(
        np.trapezoid(v, t), 135 * (1 - 0.19), rtol=1e-6
    )


def outputs():
    t = pd.read_csv(ROOT / "ranked.csv")
    p = t[t.cohort == "CONFIRMED"]
    assert len(p) == 168 and p.KIC.nunique() == 167
    assert p[["n_early", "n_late"]].to_numpy().sum() == 42663
    assert p[["windows_early", "windows_late"]].to_numpy().sum() == 23329
    choices = p.head(TOP)
    leader = choices.loc[choices.repeated.idxmax()]
    assert leader.KOI == 2675.01 and leader.a_N == 25 and leader.b_N == 158
    t = pd.read_csv(ROOT / "controls.csv")
    row = t[
        (t.cohort == "CONFIRMED")
        & (t.model == "spectrum")
        & (t.test == "top10_repeated")
    ].iloc[0]
    assert np.isclose(row.observed, leader.repeated)
    assert row.exceedances == 321 and row.trials == 1999
    t = pd.read_csv(ROOT / "sensitivity.csv")
    pairs = t[t.KOI == leader.KOI].groupby(
        ["photometry", "correct_other", "restore_cosmic", "degree"]
    )
    assert (
        len(pairs) == 24
        and (pairs.size() == 2).all()
        and pairs.score.min().max() < 1.73
    )
    f = pd.read_csv(ROOT / "lightcurves.csv")
    assert len(f) == 81 and f.url.nunique() == 81 and f.retained.sum() == 65227
    q = pd.read_csv(ROOT / "quality.csv")
    assert sorted(q[q.N == 158].quality.tolist()) == [128, 8192, 8192]
    print("Timing, quality and recovery checks passed.")


if __name__ == "__main__":
    unit()
    outputs()
