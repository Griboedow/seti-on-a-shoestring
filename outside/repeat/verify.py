"""Recompute all real placements with full-cadence masks and direct injections.

Run replay.py first for the cached QLP FITS. No measurement code is imported.
"""
from pathlib import Path
from astropy.io import fits
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
epoch, exposure = 3778.5485, 1 / 432
events = pd.read_csv(ROOT / "../../smear/events.csv")
width = events.duration_hours.values / 24
depth = events.depth_ppm.values
observed = pd.read_csv(ROOT / "anchors.csv")
controls = pd.read_csv(ROOT / "controls.csv")
recover = pd.read_csv(ROOT / "sensitivity.csv")
data = fits.getdata(ROOT / "scratch/qlp", 1)
data = data[data["QUALITY"] == 0]
t = data["TIME"].astype(float)
f = np.array([data["DET_FLUX"], data["SAP_FLUX"]], dtype=float)
ppm = 1e6 * (f - np.median(f, axis=1)[:, None]) / np.median(f, axis=1)[:, None]
scales = np.array([0, 1, 2, 5])
scores = np.full((28, 4, 2), np.nan)

for k, bkjd in enumerate(events.bkjd):
    c = epoch + (events.bkjd.values - bkjd)
    lo, hi = c - width/2, c + width/2
    overlap = np.minimum(t + exposure/2, hi[:, None]) - np.maximum(t - exposure/2, lo[:, None])
    overlap[k] = 0
    signal = np.sum(depth[:, None] * overlap.clip(min=0), axis=0) / exposure
    series = ppm[None, :, :] - scales[:, None, None] * signal
    clear = np.all((t < lo[:, None]) | (t > hi[:, None]), axis=0)
    usable = abs(t - epoch) > .15
    values = []
    for j in range(len(events)):
        if j == k:
            continue
        x = (t - c[j]) / width[j]
        left = usable & clear & (x >= -1.75) & (x < -.75)
        middle = usable & (x >= -.5) & (x < .5)
        right = usable & clear & (x >= .75) & (x < 1.75)
        if min(left.sum(), middle.sum(), right.sum()) < width[j] / (2 * exposure):
            continue
        a, b = x[left].mean(), x[right].mean()
        baseline = ((b - x[middle].mean()) * series[:, :, left].mean(axis=-1)
                    + (x[middle].mean() - a) * series[:, :, right].mean(axis=-1)) / (b - a)
        values.append((baseline - series[:, :, middle].mean(axis=-1)) / depth[j])
    assert len(values) == observed.companions[k]
    if len(values) >= 4:
        scores[k] = np.median(values, axis=0)

np.testing.assert_allclose(scores[:, 0], observed[["det", "sap"]], atol=1e-8)
for i, channel in enumerate(["det", "sap"]):
    for direction, sign in [("dip", 1), ("brightening", -1)]:
        best = controls[channel + "_" + direction]
        assert abs(best[0] - np.nanmax(sign * scores[:, 0, i])) < 1e-8
        print(channel, direction, int((best[1:] >= best[0]).sum()), "of 512 controls matched or exceeded")
    threshold = max(.5, np.percentile(controls[channel + "_dip"][1:], 99))
    found = (scores[:, :, i] > threshold).sum(axis=0)
    expected = recover[(recover.flux == channel) & (recover.location == "actual")]
    np.testing.assert_array_equal(expected.scale, scales)
    np.testing.assert_array_equal(found, expected.recovered)
    print(channel, "direct injection recovery", found)
