"""Conditional simulations of the fitted ridge and an unresolved control in real rows."""

import numpy as np
import pandas as pd

from copies import whiten
from fetch import metadata, panel
from profiles import INST, ORD, ROOT, TRACKS, fit, inputs, model, read

N = 256
SEED = 801024


def check(q, frame, rec, rng, n=N):
    _z, rate, bins, x, y = inputs(q, frame)
    p, score, _k, _amp, samples = fit(x, y, rate)
    # Row strengths are conditioned on this observed target. No implied population.
    row_gain = np.clip(samples / samples.mean(), 0.2, 2.0)
    t = 7.5 * q.dt
    shift = p[0] + p[1] * (ORD / 7.5)
    x0 = x - shift[:, None]
    rate0 = rate + p[1] / 7.5
    scale = q.hz
    f, power, _h = panel(rec)
    w = whiten(power, block=4096)
    i0 = round((q.center_MHz * 1e6 - f[0]) / scale) - 2047
    assert np.array_equal(frame, power[:, i0 : i0 + 4096])
    # Offsets sampled without replacement on a ~900 Hz lattice on both sides.
    step = round(900 / scale)
    grid = np.arange(-325, 326) * step
    grid = grid[abs(grid * scale) > 12000]
    offsets = rng.choice(grid, size=n, replace=False)
    summaries = []
    # Translation-insensitive check of power on both sides at the same time.
    left = (x0 * scale >= -75) & (x0 * scale <= -35)
    right = (x0 * scale >= 35) & (x0 * scale <= 75)

    def wings(z):
        a = (z * left).sum(1) / np.sqrt(left.sum(1))
        b = (z * right).sum(1) / np.sqrt(right.sum(1))
        return (
            a.sum() / 4,
            b.sum() / 4,
            np.sum(a * b) / 4,
            int(np.sum((a > 0) & (b > 0))),
        )

    l, r, c, positive = wings(y)
    bg = []
    for offset in offsets:
        patch = np.take_along_axis(w, i0 + bins + offset, axis=1).astype("f8")
        bg.append(wings(patch))
    bg = np.asarray(bg)
    info = {
        "scan": q.scan,
        "left": l,
        "right": r,
        "product": c,
        "both_positive": positive,
        "n": len(bg),
        "translated_ge": int((bg[:, 2] >= c).sum()),
        "p95_bg": np.quantile(bg[:, 2], 0.95),
    }
    for label, sigma in [("unresolved", INST), ("fitted", np.exp(p[2]))]:
        shape = model(x0, np.array([0.0, 0.0, np.log(sigma), 0]), rate0)[0]
        inject = shape / np.linalg.norm(shape) * score * row_gain[:, None]
        for j, offset in enumerate(offsets):
            patch = np.take_along_axis(w, i0 + bins + offset, axis=1).astype("f8")
            synthetic = patch + inject
            # One fit about the known injected position. No search over the survey.
            est, metric, _, _, _ = fit(x0, synthetic, rate0)
            summaries.append(
                {
                    "scan": q.scan,
                    "truth": label,
                    "replicate": j,
                    "bin_shift": int(offset),
                    "fwhm": 2.35482 * scale * np.exp(est[2]),
                    "offset_error_hz": est[0] * scale,
                    "slope_error": est[1] * scale / t,
                    "score": metric,
                }
            )
    return summaries, info


def main():
    rng = np.random.default_rng(SEED)
    frames, _h = read()
    rows = []
    wings = []
    for q in TRACKS[TRACKS.candidate == "mlc1"].itertuples():
        rec = next(
            r
            for r in metadata()
            if r["candidate"] == q.candidate and r["scan"] == q.scan
        )
        stats, diag = check(q, frames[q.candidate][q.scan], rec, rng)
        rows += stats
        wings.append(diag)
        print(diag, flush=True)
        for name, g in pd.DataFrame(stats).groupby("truth"):
            print(
                name,
                g[["fwhm", "offset_error_hz", "slope_error"]]
                .quantile([0.025, 0.5, 0.975])
                .round(4)
                .to_string(),
                flush=True,
            )
    pd.DataFrame(rows).to_csv(
        ROOT / "conditional_injections.csv", index=False, float_format="%.8f"
    )
    pd.DataFrame(wings).to_csv(ROOT / "wings.csv", index=False, float_format="%.7f")
    return rows


if __name__ == "__main__":
    main()
