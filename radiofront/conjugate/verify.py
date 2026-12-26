"""Recompute forecasts, all swaps and maxima via one-dimensional interval overlap."""

import itertools
from datetime import datetime

import numpy as np
import pandas as pd
from scipy.stats import linregress

from reduce import HERE, original


def check_data(data):
    raw = original().read_text().splitlines()[28:]
    keys = ["B4", "B3", "B2", "B1", "R1", "R2"]
    for row, text in zip(data.itertuples(), raw, strict=True):
        assert row.epoch == int(text[:2])
        assert row.date == datetime.strptime(text[3:9], "%y%m%d")
        assert row.phase == float(text[10:15])
        assert row.rms == float(text[52:57])
        for prefix, part, widths in [
            ("flux_", text[16:45], [4, 3, 5, 4, 4, 4]),
            ("v_", text[58:83], [4, 4, 3, 3, 3, 3]),
        ]:
            for key, width in zip(keys, widths, strict=True):
                value = part[:width].strip()
                x = getattr(row, prefix + key)
                assert float(value) == x if value else np.isnan(x)
                part = part[width + 1 :]


def primary(data):
    start = data.date.min()
    d = data.dropna(subset=["v_B2", "v_R1"])
    x = (d.date - start).dt.days.to_numpy()
    z = d.phase.to_numpy() * 2 * np.pi
    b = d.v_B2.to_numpy()
    r = d.v_R1.to_numpy()
    y = np.log(d.flux_R1.to_numpy())
    k = (d.epoch <= 25).sum()
    assert k == 18 and len(d[k:]) == 19

    def line(v):
        fitted = linregress(x[:k], v[:k])
        return fitted.intercept + x * fitted.slope

    optical = np.array([np.ones(len(z)), np.cos(z), np.sin(z)]).T
    trend = np.column_stack(
        (line(r), optical @ np.linalg.lstsq(optical[:k], y[:k], rcond=None)[0])
    )
    gain = (d.flux_R1[:k] / d.flux_B2[:k]).prod() ** (1 / k)
    pred = np.column_stack((line(r + b) - b, np.log(gain * d.flux_B2)))
    out = pd.read_csv(HERE / "predictions.csv")
    np.testing.assert_allclose(out.prediction_v, pred[:, 0])
    np.testing.assert_allclose(out.prediction_flux, np.exp(pred[:, 1]))
    np.testing.assert_allclose(out.translation_v, line(r - b) + b)
    np.testing.assert_allclose(out.trend_v, trend[:, 0])
    np.testing.assert_allclose(out.optical_flux, np.exp(trend[:, 1]))
    errors = np.abs(pred - np.column_stack((r, y)))
    hit = errors <= [0.4, np.log(1.5)]
    np.testing.assert_array_equal(out.joint, hit.all(axis=1))
    result = pd.read_csv(HERE / "result.csv").iloc[0]
    assert tuple(hit[k:].sum(axis=0)) == (result.velocity_hits, result.flux_hits)
    assert hit[k:].all(axis=1).sum() == result.joint_hits
    np.testing.assert_allclose(
        errors[k:].mean(axis=0), [result.velocity_mae, result.log_flux_mae]
    )
    res = np.column_stack((r, y)) - trend

    def score(order):
        observed = trend[k:] + res[order]
        return (np.abs(observed - pred[k:]) / [0.4, np.log(1.5)]).sum()

    identity = np.arange(k, len(d))
    actual = score(identity)
    count = 0
    for switches in itertools.product([0, 1], repeat=9):
        order = identity.copy()
        for i, swap in enumerate(switches):
            if swap:
                order[2 * i], order[2 * i + 1] = order[2 * i + 1], order[2 * i]
        count += score(order) <= actual + 1e-10
    assert count == result["rank"] and count / 512 == result.p


def velocity_ceiling(days, times, sums, tolerance):
    # Anchor one date at either velocity bound, then each other observation
    # accepts a closed interval of slopes. Check the slope interval endpoints.
    if len(set(days)) < 2:
        return len(set(days))
    best = 0
    for i, anchor in enumerate(sums):
        dt = times - times[i]
        for edge in (anchor - tolerance, anchor + tolerance):
            nonzero = dt != 0
            slopes = np.concatenate(
                [
                    (sums[nonzero] - edge + sign * tolerance) / dt[nonzero]
                    for sign in (-1, 1)
                ]
            )
            ok = np.abs(edge + slopes[:, None] * dt - sums) <= tolerance + 1e-8
            count = np.zeros(len(slopes), dtype=int)
            for day in set(days):
                count += ok[:, days == day].any(axis=1)
            best = max(best, count.max())
    return best


def check_maxima(data):
    for result in pd.read_csv(HERE / "coverage.csv").itertuples():
        blue = ["B2"] if result.assignment != "any" else ["B4", "B3", "B2", "B1"]
        red = ["R1"] if result.assignment == "fixed" else ["R1", "R2"]
        tracks = []
        for row in data[data.epoch > 25].itertuples():
            for a, b in itertools.product(blue, red):
                s = getattr(row, "v_" + a) + getattr(row, "v_" + b)
                ratio = getattr(row, "flux_" + b) / getattr(row, "flux_" + a)
                if np.isfinite(s):
                    tracks.append(
                        (
                            row.epoch,
                            (row.date - data.date.min()).days / 365.25,
                            s,
                            ratio,
                        )
                    )
        days, times, sums, ratio = np.array(tracks).T
        assert len(tracks) == result.pairs and len(set(days)) == result.dates
        assert (
            velocity_ceiling(days, times, sums, result.tolerance) == result.velocity_max
        )
        flux = joint = 0
        # Try the opposite endpoints of all gain intervals.
        for gain in ratio * 1.5:
            use = np.abs(np.log(ratio / gain)) <= np.log(1.5) + 1e-9
            flux = max(flux, len(set(days[use])))
            joint = max(
                joint,
                velocity_ceiling(days[use], times[use], sums[use], result.tolerance),
            )
        assert (flux, joint) == (result.flux_max, result.joint_max)
        y = result.sum_at_start + result.sum_per_year * times
        good = (np.abs(y - sums) <= result.tolerance + 1e-8) & (
            np.abs(np.log(ratio / result.gain_example)) <= np.log(1.5) + 1e-8
        )
        assert set(days[good]) == set(map(int, result.matched_epochs.split()))
        assert len(set(days[good])) == joint


if __name__ == "__main__":
    data = pd.read_csv(HERE / "water.csv", parse_dates=["date"])
    check_data(data)
    primary(data)
    check_maxima(data)
    print("Verified 50 dates, 37 forecasts, 512 swaps and six sets of maxima.")
