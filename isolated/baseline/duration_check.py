"""Offline cross-check of the fixed duration trials, photometry and recovery counts."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WIDTHS = (1, 2, 4, 6, 8, 12, 24, 48)
CONFIGS = [(0, 0)] + [(w, p) for w in WIDTHS for p in (0, 0.25)]
KEYS = ["source_id", "shift"]
WINDOWS = ("short", "long")


def average(t, width):
    """Split each exposure at every corner, integrating the linear pieces exactly."""
    if width == 0:
        return np.zeros_like(t)
    lo, hi = t - 0.25, t + 0.25
    knots = width * np.array([-0.5, -0.25, 0.25, 0.5])
    x = np.column_stack((lo, np.clip(knots, lo[:, None], hi[:, None]), hi))
    y = np.clip(2 - 4 * np.abs(x) / width, 0, 1)
    # The 1/2 in the trapezoid rule cancels the 1/2 hour exposure duration.
    return ((y[:, 1:] + y[:, :-1]) * np.diff(x, axis=1)).sum(axis=1)


def kernel():
    from durations import fraction

    for width in WIDTHS:
        corners = width * np.array([-0.5, -0.25, 0.25, 0.5])
        x = np.concatenate(
            [
                np.linspace(-width, width, 1025),
                (corners[:, None] + [-0.25, 0, 0.25]).ravel(),
                np.array([-500.0, 500.0]),
            ]
        )
        np.testing.assert_allclose(fraction(x, width), average(x, width), atol=1e-10, rtol=0)
        # Any complete grid of adjacent 30-minute bins must contain 3/4 width of loss.
        for offset in (0, 0.013, 0.125, 0.25):
            grid = np.arange(-50.0, 50.0, 0.5) + offset
            np.testing.assert_allclose(
                np.sum(fraction(grid, width)) * 0.5, width * 0.75, atol=1e-9, rtol=0
            )


def controls():
    w = pd.read_csv(HERE / "windows.csv")
    use = (w.status == "usable") & (w.edge >= 3) & (w["shift"] != 0)
    entries = w[use].set_index([*KEYS, "window"])
    assert entries.index.is_unique
    short, long = [entries.xs(k, level="window") for k in WINDOWS]
    paired = short.index.intersection(long.index)
    equal = pd.read_csv(HERE / "equal.csv")
    expected = equal[equal["shift"] != 0].set_index(KEYS)
    assert expected.index.is_unique and set(paired) == set(expected.index)
    assert len(paired) == 92 and paired.get_level_values(0).nunique() == 16
    return paired, entries


def frame_fractions(midpoints):
    from durations import fraction

    traces = []
    for width, phase in CONFIGS:
        delta = midpoints - phase * width
        expected = average(delta, width)
        np.testing.assert_allclose(fraction(delta, width), expected, atol=1e-9, rtol=0)
        traces.append(expected)
    return np.array(traces)


def totals(trials):
    saved = pd.read_csv(HERE / "duration_counts.csv").set_index(["width", "phase"])
    assert saved.index.is_unique and set(saved.index) == set(CONFIGS)
    for config in CONFIGS:
        group = trials.xs(config, level=["width", "phase"])
        assert len(group) == 92
        left, right = [group[k].astype(int) for k in WINDOWS]
        delta = right - left
        net = delta.groupby(level="source_id").sum()
        assert len(net) == 16
        expected = {
            "short": int(left.sum()),
            "long": int(right.sum()),
            "both": int((left * right).sum()),
            "long_only": int((delta == 1).sum()),
            "short_only": int((delta == -1).sum()),
            "stars_with_gain": delta[delta > 0].index.get_level_values(0).nunique(),
            "stars_net_gain": int((net > 0).sum()),
            "stars_net_loss": int((net < 0).sum()),
        }
        assert saved.loc[config].to_dict() == expected
    for width in (1, 8, 48):
        line = saved.loc[(width, 0)]
        print(
            f"Centered {width} h: short {line.short}, long {line.long}, net gain on {line.stars_net_gain} stars"
        )


def run(pixels=False):
    kernel()
    keys, entries = controls()
    trial = pd.read_csv(HERE / "durations.csv").set_index([*KEYS, "width", "phase"]).sort_index()
    assert trial.index.is_unique and set(trial.index) == {(*k, *c) for k in keys for c in CONFIGS}
    zero = trial.xs((0, 0), level=["width", "phase"])
    for mode in WINDOWS:
        assert trial[mode].dtype == bool
        base = entries.xs(mode, level="window").loc[zero.index]
        np.testing.assert_array_equal(zero[mode], base.hit)
        np.testing.assert_array_equal(zero[mode + "_status"], base.status)
        np.testing.assert_allclose(
            zero[mode + "_score"], np.minimum(base.score, base.sky_score), atol=1e-8, rtol=0
        )
        np.testing.assert_allclose(zero[mode + "_loss"], base.loss, atol=1e-8, rtol=0)
        hit = trial[mode]
        assert (trial.loc[hit, mode + "_status"] == "usable").all()
        assert (trial.loc[hit, mode + "_score"] >= 5).all()
    print("Both unmodified scores, losses and decisions match all 92 controls.")
    ranks = pd.read_csv(HERE / "ranked.csv")
    assert set(ranks.source_id) == set(keys.get_level_values(0))
    for r in ranks.itertuples():
        with np.load(HERE / f"s{r.sector}_{r.source_id}.npz") as f:
            m = dict(f)
        for sid, h in keys:
            if sid != r.source_id:
                continue
            t = (m["t"] - r.tdb - h) * 24
            weights = frame_fractions(t)
            q = trial.loc[(sid, h)].loc[CONFIGS]
            np.testing.assert_allclose(
                q.center_weight, weights[:, np.argmin(abs(t))], rtol=0, atol=1e-9
            )
            if pixels and sid == ranks.source_id.iloc[0]:
                replay(r, m, t, weights, q)
    if pixels:
        first = ranks.source_id.iloc[0]
        print(f"Independent pixel replay: {len(trial.loc[first])} trials for Gaia {first}.")
    print(f"Checked frame-integrated weights and all {len(trial)} locked keys.")
    totals(trial)


def replay(r, m, t, weights, group):
    """Refit both windows on all trials of the first target with independent sky code."""
    from independent import statistics, subtract

    y, x = np.indices((21, 21))
    pos = x - m["x"] + 1j * (y - m["y"])
    radius = abs(pos)
    j = int(np.argmin(abs(t)))
    err = m["err"].astype(float)
    flux = m["flux"].astype(float)
    valid = np.isfinite(err) & np.isfinite(flux) & (err > 0)
    clean = valid[:, radius <= 3].all(1) & (m["quality"] == 0)
    assert clean[j] and 900 - abs(t[j]) * 3600 >= 3
    mag = r.phot_g_mean_mag + np.polyval([-0.00522555, 0.0891337, -0.633923, 0.0324473], r.bp_rp)
    rate = 10 ** (0.4 * (20.44 - mag)) * r.g_loss
    psf = np.exp(-0.5 * (radius / 0.9) ** 2)
    psf *= rate / psf.sum()
    for mode in WINDOWS:
        if mode == "long":
            usable = clean & (abs(t) >= 10) & (abs(t) <= 20)
        else:
            usable = clean & (abs(t - t[j]) <= 3.5) & (abs(np.arange(len(t)) - j) <= 6)
        early = np.flatnonzero(usable & (t < t[j]))
        late = np.flatnonzero(usable & (t > t[j]))
        flanks = np.r_[early, late]
        assert min(len(early), len(late)) >= (8 if mode == "long" else 4)
        ids = np.r_[flanks, j]
        for config, weight in zip(CONFIGS, weights, strict=True):
            images = np.where(valid[ids], flux[ids] - weight[ids, None, None] * psf, np.nan)
            ref = np.median(images[:-1], axis=0)
            gy, gx = np.gradient(ref)
            matrix = np.stack(
                [np.ones_like(radius), pos.real, pos.imag, ref - np.nanmedian(ref), gx, gy], axis=-1
            )
            good = valid[j] & np.isfinite(matrix).all(axis=2)
            area = (radius > 3) & (radius < 9.5) & good
            scores = []
            for model in (matrix, matrix[:, :, :3]):
                fit = {
                    i: subtract(img, err[i], ref, model, area)
                    for i, img in zip(ids, images, strict=True)
                }
                score, loss, _ = statistics(early, late, fit[j], fit, model, err[j], radius <= 2)
                scores.append(score)
                if model.shape[2] == 6:
                    np.testing.assert_allclose(
                        loss, group.loc[config, mode + "_loss"], atol=2e-6, rtol=0
                    )
                    missing = np.median([fit[i][0] for i in flanks], axis=0) - fit[j][0]
                    use = radius <= 2.4
                    mass = np.maximum(0, missing[use])
                    offset = abs(np.dot(pos[use], mass)) / mass.sum() if mass.sum() else np.inf
                    field = []
                    for theta in np.arange(8) * np.pi / 4:
                        aperture = abs(pos - 7 * np.exp(1j * theta)) <= 2
                        if good[aperture].all():
                            field.append(
                                statistics(early, late, fit[j], fit, model, err[j], aperture)[0]
                            )
            np.testing.assert_allclose(
                min(scores), group.loc[config, mode + "_score"], atol=2e-6, rtol=0
            )
            passed = (
                min(scores) >= 5
                and offset <= 1
                and len(field) >= 7
                and sum(z >= 5 for z in field) < 2
            )
            assert passed == group.loc[config, mode]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--pixels", action="store_true", help="Refit all trials on the first ranked star"
    )
    run(**vars(cli.parse_args()))
