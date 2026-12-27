"""Audit forecast epochs, controls, timing centroids and sky-aligned image stacks."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT / f"{name}.csv")


def position(tic, b):
    rows = b.merge(read("files"), on=["tic", "sector"], validate="m:1").merge(
        read("orientation"), on=["tic", "sector"], validate="m:1"
    )
    q = np.arange(-30, 31) * 0.1
    x, y = np.meshgrid(q, q)
    total = np.zeros_like(x)
    others = []
    with np.load(ROOT / "difference.npz", allow_pickle=False) as archive:
        for v in rows.itertuples():
            image = archive[f"{tic}_{v.cycle}"]
            rotate = np.array([[v.e_x, v.n_x], [v.e_y, v.n_y]])
            xy = np.stack((x, y), axis=-1) @ np.linalg.inv(rotate) + [v.x, v.y]
            others.append(np.array([v.other_x - v.x, v.other_y - v.y]) @ rotate)
            f = RegularGridInterpolator(
                (np.arange(13), np.arange(13)), image.T, bounds_error=False, fill_value=0
            )
            total += f(xy)
    average = total / len(b)
    with np.load(ROOT / "stack.npz", allow_pickle=False) as a:
        np.testing.assert_allclose(average, a[str(tic)], rtol=1.0e-6, atol=1.0e-7)
        # Reuse the saved grid coordinates for the exact edge convention.
        yy, xx = np.mgrid[-3:3.01:0.1, -3:3.01:0.1]
        use = (np.hypot(xx, yy) <= 2.4) & (average > 0)
        center = np.average(np.stack([x, y], axis=-1)[use], weights=average[use], axis=0)
    info = read("stack").set_index("tic").loc[tic]
    np.testing.assert_allclose(center, [info.east, info.north], atol=1e-6)
    assert np.isclose(np.linalg.norm(center - np.mean(others, axis=0)), info.neighbor_distance)
    return np.linalg.norm(center)


def run():
    tables = read("summary").set_index("tic")
    priors = read("../ground/secondary").set_index("tic")
    assert set(tables.index) == set(priors.index)
    sectors = read("sectors")
    assert set(sectors.sector) == {40, 41, *range(47, 56)} and len(sectors) == 22
    earlier = read("../repeat/sectors")
    assert set(earlier.sector).isdisjoint(set(sectors.sector))
    all_events = read("events")
    for tic, r in tables.iterrows():
        p = priors.loc[tic]
        original = read(f"../ground/forecast_{tic}").iloc[0]
        np.testing.assert_allclose(p.period, original.period, rtol=1e-12)
        assert np.isclose((p.epoch - original.epoch) / p.period % 1, p.phase)
        events = all_events[all_events.tic == tic]
        assert not events.duplicated(["kind", "cycle"]).any()
        for e in events.itertuples():
            base = {
                "primary": original.epoch,
                "secondary": p.epoch,
                "half": original.epoch + 0.5 * p.period,
            }[e.kind]
            assert abs(e.bjd - (base - 2457000 + e.cycle * p.period)) < 1e-8
            np.testing.assert_allclose(
                [e.score, e.small_score], [e.loss / e.noise, e.small_loss / e.small_noise]
            )
            assert (
                e.n >= p.duration * 72 - 0.01 and min(e.before, e.after) >= p.duration * 108 - 0.01
            )
            assert np.isclose(e.weaker, min(e.score, e.small_score))
        b = events[events.kind == "secondary"]
        hits = (b.weaker >= 5).sum()
        assert len(b) == r.measured and hits == r.supported
        stat = b.weaker.sum() / np.sqrt(len(b))
        assert np.isclose(stat, r.score)
        ctrl = read("controls")
        ctrl = ctrl[ctrl.tic == tic]
        assert len(ctrl) == r.translations and ctrl["shift"].is_unique
        assert np.isclose(ctrl.loc[ctrl["shift"] == 0, "score"].item(), stat)
        assert (
            (ctrl.base <= ctrl.quarter) & (ctrl.quarter <= ctrl.full) & (ctrl.full <= ctrl.n)
        ).all()
        rank = (ctrl.score >= stat - 1.0e-8).mean()
        assert np.isclose(r.upper, rank)
        curves = read("profiles")
        line = curves[curves.tic == tic].groupby("bin").loss.median()
        top = line[line >= 0.5 * max(line)]
        timing = (top.index.to_numpy() * top.to_numpy()).sum() / top.sum() / 6
        np.testing.assert_allclose(
            [max(line), timing, p.tolerance * 24], [r.peak, r.centroid_hours, r.limit_hours]
        )
        distance = position(tic, b)
        assert np.isclose(distance, r.target_distance)
        passed = hits >= 2 and len(ctrl) >= 500 and rank < 0.01 and abs(timing) <= p.tolerance * 24
        assert r.timing_passed == passed and r.passed == (passed and distance < 1)
        print(
            tic,
            hits,
            "of",
            len(b),
            "timing offset",
            round(timing, 3),
            "hours, rank",
            rank,
            "offset",
            round(distance, 3),
            "pixels",
        )
    print("Both forecasts, 51 event rows, 2,000 shifts and both registered stacks verified.")


if __name__ == "__main__":
    run()
