"""Regression, archive matching and phase-error checks."""

import numpy as np
import pandas as pd

from orbit import E_P, E_T0, T0, F, P, harmonics, phase, phase_err
from retrieve import ROOT, SCRATCH, TIC
from wise import fit, series, visit


def check():
    tic = (SCRATCH / "tic.tsv").read_text(encoding="UTF8")
    match = [s for s in tic.splitlines() if s.strip().startswith(str(TIC) + "\t")]
    assert len(match) == 1
    fields = match[0].split()
    assert abs(float(fields[3]) - 290.189) < 1 and abs(float(fields[4]) + 788.782) < 1
    d = pd.read_csv(ROOT / "wise.csv")
    tgt = d[d.source == "LHS1817"]
    a = tgt[tgt.run == "four"]
    assert len(a[a.band == 4]) == 14 and len(a[(a.band == 4) & a.sigmpro.isna()]) == 1
    assert a[(a.band == 3) & ~a.quality].scan_id.tolist() == ["02777a"]
    assert a[a.band >= 2].sat.max() == 0
    assert (tgt.offset < 0.6).all()
    for b in [2, 3, 4]:
        good = a[(a.band == b) & a.sigmpro.notna()]
        assert np.allclose(good.mpro, good.zero - 2.5 * np.log10(good.flux), atol=0.002)
    v = visit(a[(a.band == 2) & a.quality])
    t, _y, e = series(v)
    fake = 1 + harmonics(t, F) @ np.array([0.03, -0.01])
    assert np.allclose(fit(t, fake, e)[0], [1, 0.03, -0.01])
    assert np.allclose(phase(t + P), phase(t), atol=2.0e-8)
    # Verify analytic phase propagation, retaining the shared epoch and period.
    rng = np.random.default_rng(5912)
    periods = rng.normal(P, E_P, 50000)
    zeros = rng.normal(T0, E_T0, 50000)
    shift = (t[0] - zeros) / periods - (t[0] - T0) / P
    assert abs(np.std(shift) / phase_err(t[0]) - 1) < 0.015
    optical = pd.read_csv(ROOT / "optical.csv")
    assert set(optical.sector) == {19, 20, 59, 60}
    assert optical[optical["product"] == "PDCSAP"].used.sum() == 61206
    assert optical.orbit_r2.min() > 0.89 and optical.daily_r2.max() < 0.002
    q = pd.read_csv(ROOT / "harmonics.csv")
    w = q[(q.source == "LHS1817") & (q.band == 2)]
    assert np.allclose(w.frac, [0.05798, 0.05634], atol=0.00002)
    assert (w.peak > 0.9).all() and (w.peak < 1).all()
    s = pd.read_csv(ROOT / "spectrum.csv").set_index("test")
    assert 2.46 < s.at["W3_over_W2", "estimate"] < 2.48
    assert s.at["W3_over_W2", "template_ratio"] > 8.4
    late = pd.read_csv(ROOT / "seasons.csv")
    w2 = late[(late.source == "LHS1817") & (late.band == 2)]
    assert len(w2) == 21 and w2.n.sum() == 300 and w2.n_frames.sum() == 326
    print("Archive, coordinate, flux scale, phase and recovery checks passed.")


if __name__ == "__main__":
    check()
