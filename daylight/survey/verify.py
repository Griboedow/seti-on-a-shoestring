"""Offline survey replay and independent coverage, trapezoid and timing checks."""

from pathlib import Path

import acquire
import bridge
import exception
import ground
import holdout
import numpy as np
import pandas as pd
import ramps
import scan
from freeze import combined

ROOT = Path(__file__).resolve().parent


def check(name, frame):
    got = pd.read_csv(ROOT / f"{name}.csv")
    pd.testing.assert_frame_equal(
        got,
        frame.reset_index(drop=True),
        check_dtype=False,
        check_exact=False,
        atol=2e-10,
        rtol=1e-10,
    )


def independent(stars, bins, results):
    assert stars.index.is_unique and len(stars) == 1770
    assert (stars.tmag.between(13.5, 15.5)).all()
    active = stars.dropna(subset=["sha256"])
    assert active.sha256.str.fullmatch("[a-f0-9]{64}").all()
    assert active.sha256.is_unique
    for tic, url in stars.url.items():
        assert url in [acquire.url(tic), acquire.mast(tic)]
    assert not bins.duplicated(["tic", "quarter"]).any()
    assert set(bins.tic) <= set(active.index)
    assert (bins["count"] >= 90).all()
    assert (bins[["sap", "pdc"]] > 0).all().all()
    assert not bins.quarter.between(11129, 11133).any()
    assert (
        bins.groupby("tic")["count"].sum() <= active.good.reindex(bins.tic.unique()).sort_index()
    ).all()
    # Direct counting from time tags, independent of the cumulative sum implementation.
    available = {k: set(v.quarter - 11080) for k, v in bins.groupby("tic")}
    support = results["coverage"]
    assert set(support.tic) == set(active.index[active.crowding >= 0.25])
    counts = {}
    for star in support.tic.unique():
        ok = available.get(star, set())
        for days in (2, 3, 4, 6):
            w = 4 * days
            starts = [
                b
                for b in range(105 - w + 1)
                if set(range(b, b + w)) <= ok
                and len(ok.intersection(range(b - 14, b - 2))) >= 8
                and len(ok.intersection(range(b + w + 2, b + w + 14))) >= 8
            ]
            counts[star, days] = len(starts)
            assert all(abs(b + w / 2 - 52) > 2 for b in starts)
    for r in support.itertuples():
        assert counts[r.tic, r.width] == r.opportunities
    # Compare every selected event with a direct calculation on native bin medians.
    for r in results["windows"].itertuples():
        t = bins[bins.tic == r.tic]
        dt = t.quarter / 4 - r.start
        c = t[(dt >= 0) & (dt < r.width)]
        before = t[(dt >= -3.5) & (dt < -0.5)]
        after = t[(dt >= r.width + 0.5) & (dt < r.width + 3.5)]
        assert len(c) == 4 * r.width and min(len(before), len(after)) >= 8
        for key in ["sap", "pdc"]:
            ref = pd.concat([before[key], after[key]])
            scale = active.loc[r.tic, "crowding"] if r.group == "blend" and key == "sap" else 1.0
            base = ref.median()
            drop = (base - c[key]) / (base * scale) * (1 if r.sign == "fade" else -1)
            noise = max(0.005, 1.4826 * abs(ref - base).median() / base / scale)
            assert np.isclose(drop.median(), getattr(r, key + "_depth"))
            assert np.isclose(noise, getattr(r, key + "_noise"))
            hit = (
                min(drop.iloc[0], drop.iloc[-1]) >= 0.03
                and (drop >= 0.03).mean() >= 0.75
                and drop.median() >= max(0.07, 5 * noise)
                and abs(before[key].median() - after[key].median()) <= 0.03 * base * scale
            )
            assert bool(hit) == getattr(r, key)
    for center in [24, 51.5, 52]:
        for w in [8, 12, 16, 24]:
            t = np.arange(105 * 32) / 32 + 1 / 64
            d = np.clip(2 - abs(t - center) / (w / 4), 0, 1)
            np.testing.assert_allclose(
                scan.profile(center, w), d.reshape(105, 32).mean(1), atol=1e-12
            )


def verify():
    stars, bins = scan.load()
    results = scan.actual(stars, bins)
    independent(stars, bins, results)
    results.update(bridge.run(stars, bins))
    results.update(ramps.run(stars, bins))
    results.update(holdout.run())
    results["injections"] = scan.power(stars, bins)
    for name, table in results.items():
        check(name, table)
    out = combined(results["continuous"], results["edge_events"], results["ramp_events"])
    check("forecast", out)
    cones = pd.read_csv(ROOT / "cones.csv")
    points = pd.read_csv(ROOT / "palomar.csv")
    assert set(ground.forecasts().tic) == set(cones.tic)
    for row in cones.itertuples():
        assert abs(stars.loc[row.tic, "ra"] - row.ra) < 1e-7
        assert abs(stars.loc[row.tic, "dec"] - row.dec) < 1e-7
        assert row.rows == sum(points.tic == row.tic)
    tests, visits = ground.test(cones, points)
    check("tests", tests)
    check("nights", visits)
    p = exception.predicted(stars, bins)
    check("peers", exception.peers(stars, bins))
    meta = pd.read_csv(ROOT / "exception_cone.csv")
    samples = pd.read_csv(ROOT / "exception_observations.csv")
    assert (
        len(meta) == 1
        and meta.tic.iloc[0] == exception.TIC
        and int(meta.rows.iloc[0]) == len(samples)
    )
    assert np.isclose(stars.at[exception.TIC, "ra"], meta.ra.iloc[0]) and np.isclose(
        stars.at[exception.TIC, "dec"], meta.dec.iloc[0]
    )
    extra, per_night = ground.test(meta, samples, p)
    check("exception_checks", extra)
    check("exception_visits", per_night)
    print(
        f"Checked {stars.sha256.count():,} products, {len(bins):,} bins, {results['coverage'].opportunities.sum():,} boxes, {len(out)} forecasts plus one diagnostic, {len(tests) + len(extra)} ground tests and all injection tables."
    )


if __name__ == "__main__":
    verify()
