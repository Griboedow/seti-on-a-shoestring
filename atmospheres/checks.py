"""Numerical, provenance and regression checks for the atmospheric analysis."""
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

from acquire import CACHE, LAB
from lab import bands, curves
from signals import columns, combine, fit, select, spectra
from visits import atmospheric_fit, visit_rows, visits


def check_inputs():
    assert all((CACHE / (k + ".jpg")).exists() for k in LAB)
    d, v = spectra(), visits()
    assert len(d) == 1083 and len(v) == 4590
    assert set(v.visit) == {"B1", "B2", "C1", "C2", "C3"}
    assert d.query("detector == 'MIRI'").pipeline.nunique() == 13
    for (p, visit, detector), data in v.groupby(["pipeline", "visit", "detector"]):
        wave, half, depth, error = columns(data)
        assert np.all(np.diff(wave) > 0) and np.all(error > 0)
        assert 2400 < np.median(depth) < 3300
        np.testing.assert_allclose(half, .002, atol=1e-8)
    expected = {"DMS": [3.38, 6.96, 9.7], "CH4": [3.30, 7.65],
                "C2H6": [3.35, 6.8], "C2H4": [3.35, 6.92, 10.53]}
    for species, positions in expected.items():
        peaks = [w[s.argmax()] for w, s in curves(species)]
        np.testing.assert_allclose(peaks, positions, rtol=0., atol=.09)
    # Binning a constant-width pair reproduces the mean of its halves.
    x = np.array([3.35, 6.90, 9.70])
    w = np.array([.008, .110, .105])
    coarse = bands(x, w, "DMS")
    halves = (bands(x - w/2, w/2, "DMS") + bands(x + w/2, w/2, "DMS")) / 2
    np.testing.assert_allclose(coarse, halves, atol=1e-9)
    return d, v


def check_projection(rows, model):
    for corr in [0., .5]:
        f = model(rows, corr=corr)
        x, _, y, _ = columns(rows)
        np.testing.assert_allclose([f.weights.sum(), f.weights @ x, f.weights @ f.shape], [0., 0., 1.], atol=1e-9)
        np.testing.assert_allclose(f.weights @ y, f.coef, atol=1e-8)
        np.testing.assert_allclose(f.weights @ f.cov @ f.weights, f.error ** 2, rtol=1e-8)
        # Refit a direct injection into the actual observed spectrum, also
        # perturbing the local continuum to test its removal.
        clone = rows.copy()
        clone["depth_ppm"] = y + 20 * f.shape + 110 + 48 * x
        injected = model(clone, corr=corr)
        np.testing.assert_allclose(injected.coef - f.coef, 20., atol=1e-7)
        np.testing.assert_allclose(injected.chisq, f.chisq, atol=1e-7)


def regression():
    f = pd.read_csv("fits.csv")
    f = f.query("mode == 'reference' and species == 'DMS'")
    assert len(f) == 30
    assert f.query("region == 'red'").z.max() < 1.
    p = pd.read_csv("predictions.csv")
    assert len(p.query("mode == 'reference'")) == 52 and p.conjunction_p.min() > .1
    v = pd.read_csv("visit_fits.csv")
    pairs = pd.read_csv("held_out.csv")
    for r in pairs.itertuples():
        subset = v.loc[(v.pipeline == r.pipeline) & (v["mode"] == r.mode) & v.visit.isin(["C2", "C3"])]
        assert len(subset) == 2
        np.testing.assert_allclose(combine(subset.coef, subset.se), [r.coef, r.se], atol=1e-7)
    np.testing.assert_allclose(pairs.query("mode == 'physical'").z, [.5075811, -1.3104639], atol=1e-5)
    ranks = pd.read_csv("alignment_ranks.csv")
    assert int((ranks["rank"] == 1).sum()) == 1 and len(ranks) == 78
    assert not (ranks.query("epoch == 'held'")["rank"] == 1).any()
    assert pd.read_csv("alignment_null.csv").p_best_any_shift.between(.06, .08).all()
    recovery = pd.read_csv("recovery.csv")
    rates = recovery.query("noise_corr == 0 and amplitude == 0")
    assert rates.pooled_5pc.between(.045, .055).all()
    transfer = pd.read_csv("atmosphere_transfer.csv")
    methane = transfer.query("mode == 'reference' and band == 'CH4_3.3'")
    np.testing.assert_allclose(methane.z, [3.98901, 3.05532], atol=2e-5)
    assert (methane.p_block10 < .02).all()
    with Image.open(Path("spectral_check.png")) as image:
        image.verify()


if __name__ == "__main__":
    data, per_visit = check_inputs()
    for location, name in [("near", "exoTEDRF"), ("blue", "JExoRES"), ("red", "JExoRES")]:
        check_projection(select(data, location, name), lambda d, **kw: fit(d, location, **kw))
    for code in ["C2", "C3"]:
        check_projection(visit_rows(per_visit, "Eureka", code), atmospheric_fit)
    regression()
    print("Source tables, digitization, GLS, direct injections, independent visits and null checks passed.")
