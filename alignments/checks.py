"""Run numerical invariants and regression tests on the public data products."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from geometry import DRAWS, LABELS
from orbit import GM, elements, initial
from search import (prepare, get_weights, distribution, centered, eligible, statistic,
                    pvalue, SEED, CLIP)
from sources import CACHE


def check_orbits():
    mass, start = initial(elements())
    np.testing.assert_allclose(np.average(start, axis=1, weights=mass), 0., atol=1e-14)
    def energy(u):
        r, v = u
        i,j = np.triu_indices(8, 1)
        dist = np.linalg.norm(r[i]-r[j], axis=1)
        return .5*np.sum(mass*np.sum(v*v, axis=1)) - GM*np.sum(mass[i]*mass[j]/dist)
    with np.load(CACHE / "orbit.npz") as f:
        err = max(abs(energy(s)/energy(start)-1.) for s in f["state"][::90])
    assert err < 1.e-8
    transit = pd.read_csv("transit_check.csv")
    residual = np.abs(transit.diff_published_s.dropna().to_numpy())
    assert len(residual) == 124 and np.median(residual) < 1. and np.quantile(residual,.95) < 9.
    print("Maximum sampled relative energy drift", err)


def check_geometry():
    with np.load(CACHE / "geometry.npz") as g:
        assert len(g["t"]) == 115860 and np.all(np.diff(g["t"])>0)
        for key in ["main", "narrow", "wide", "blocked", "nominal", "occult", "flipped", "tilted"]:
            counts = g[key].astype(np.int16)
            assert np.all(counts[::2]+counts[1::2] <= DRAWS)
        assert np.all(g["narrow"] <= g["main"]) and np.all(g["main"] <= g["wide"])
        assert np.all(g["blocked"] <= g["occult"])
        assert np.all(g["main"].astype(int)+g["blocked"] <= DRAWS)
    with np.load(CACHE / "injection_masks.npz") as d:
        assert not np.bitwise_and(d["visible"][:,::2], d["visible"][:,1::2]).any()


def check_rotation():
    # A direct small-array calculation checks both FFT sign and mask alignment.
    weights = np.array([[.25, 0., .5, 1., 0.], [1., 0., 0., .1, .6]])
    mask = np.array([True, True, False, True, True])
    y = np.array([3., 1., 500., 2., -4.])
    pieces = [slice(0,5)]
    out = distribution(weights, y, mask, pieces, 230, n=49)
    centered_y = centered(y, mask, pieces)
    shift = np.random.default_rng(230).integers(5, size=49)
    actual = np.stack([statistic(weights @ np.roll(centered_y,k), weights**2 @ np.roll(mask,k))
                       for k in shift])
    np.testing.assert_allclose(out["null"] * out["sd"] + out["mean"], actual, atol=1e-10)


def check_results(core):
    t, raw, mask, sigma, parts = prepare()
    assert mask.sum() == 88408 and len(parts) == 2
    assert t[parts[1][0].start]-t[parts[0][-1].stop-1] > 5.
    w = get_weights()
    good = eligible(w, mask, parts)
    assert good.sum() == 7
    results = json.loads(Path("summary.json").read_text(encoding="utf-8"))
    scores = pd.read_csv("scores.csv")
    best = scores.query("eligible and segment == 'early'").nlargest(1,"z").iloc[0].direction
    assert best == results["selected"] == "d>c"
    j = LABELS.index(best)
    for i, segment in enumerate(["early", "late"]):
        y = centered(np.clip(raw, -CLIP*sigma, CLIP*sigma), mask, parts[i])
        with np.load(CACHE / (segment + "_null.npz")) as d:
            np.testing.assert_allclose(w @ y, d["dot"], atol=1e-6)
            if i == 1:
                assert np.isclose(pvalue(d["null"][:, j],d["z"][j]), results["held_p"])
    assert np.isclose(results["held_p"], .40945, atol=.003)
    assert np.isclose(results["joint_p"], .7966, atol=.004)
    rr = pd.read_csv("recovery.csv")
    assert (rr.tests == 84).all()
    np.testing.assert_allclose(rr.recovered, [0,0,0,28,81,84], atol=1)
    np.testing.assert_allclose(rr.recalibrated.dropna(), [26,80], atol=1)
    if core:
        return
    check = pd.read_csv("pixel_checks.csv").set_index("direction")
    for direction in ["d>b", "d>e"]:
        row = check.loc[direction]
        assert row.pdc_ppm > 200000 and abs(row.compact_ppm) < 3000
        assert row.increasing_pixels > 110
    assert check.loc["b>c","peak_lead_min"] > 39
    dips = pd.read_csv("transit_recovery.csv")
    assert (dips.median_depth_ppm > 0).all() and dips.n.sum() == 107 and dips.positive.sum() == 101
    flares = pd.read_csv("flare_rates.csv").set_index("direction")
    assert len(pd.read_csv("flare_peaks.csv")) == 36
    assert abs(flares.loc["any", "p"] - .14835) < .003
    assert flares.loc["d>c", "p_max42"] > .6
    assert Path("alignment_check.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", action="store_true")
    args = parser.parse_args()
    check_orbits()
    check_geometry()
    check_rotation()
    check_results(args.core)
    print("Dynamical, masks, timing, split, randomization and recovery checks passed.")
