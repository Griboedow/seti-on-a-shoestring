"""Velocity masks and optical registration for Mon-1144 spectral diagnostics."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d, median_filter

from measure import TICKS, fetch, flux, stars, ticks
from spectral_times import MON

C = 299792.458
ALPHA = 6562.80
HELIUM = 6678.15
LITHIUM = 6707.81


def optical_scale(dates):
    raw = pd.concat([fetch(h, stars().index, 2)[MON] for h in ["early", "reserve"]])
    full = flux(raw, "mag_r")
    full = full / np.median(full)
    times = full.index.to_numpy()
    o = []
    for row in dates.itertuples():
        in_window = abs(times - ticks(row.hmid)) <= 3_500_000
        within = (times >= ticks(row.hstart)) & (times <= ticks(row.hend))
        o.append(
            {
                "n_corot": int(in_window.sum()),
                "n_during": int(within.sum()),
                "corot": float(np.median(full[in_window]))
                if in_window.sum() >= 3
                else np.nan,
                "corot_during": float(np.median(full[within]))
                if within.any()
                else np.nan,
            }
        )
    return pd.DataFrame(o), times / TICKS, full.to_numpy()


def smooth(w, y, valid):
    # Interpolate for the filter only. Keep the unmasked coverage vector separately.
    return median_filter(np.interp(w, w[valid], y[valid]), size=3, mode="nearest")


def li_reference(spectra):
    # All observations are in the same heliocentric convention. The broad window
    # spans either air or vacuum wavelengths. Keep this fixed in the sensitivity runs.
    grid = np.arange(6698.0, 6716.0, 0.01)
    profiles = []
    for w, f, valid in spectra:
        observed = smooth(w, f, valid)
        side = ((w >= 6699) & (w <= 6704)) | ((w >= 6711) & (w <= 6715))
        base = np.median(observed[side & valid])
        if base > 0:
            profiles.append(np.interp(grid, w, observed) / base)
    avg = gaussian_filter1d(np.median(profiles, axis=0), 0.18 / 0.01)
    mask = (grid >= 6706.9) & (grid <= 6710.75)
    li = grid[mask][np.argmin(avg[mask])]
    return li / LITHIUM


def normalize(w, smoothed, valid, intervals):
    midpoints = []
    levels = []
    for lo, hi in intervals:
        mask = (w >= lo) & (w <= hi)
        if not mask.sum() or valid[mask].mean() < 0.90:
            return None
        level = np.median(smoothed[mask & valid])
        if not np.isfinite(level) or level <= 0:
            return None
        midpoints.append((lo + hi) / 2.0)
        levels.append(level)
    slope = (levels[1] - levels[0]) / (midpoints[1] - midpoints[0])
    continuum = levels[0] + slope * (w - midpoints[0])
    return smoothed / continuum


def integrate(w, y, valid, rest, v_lo, v_hi):
    lo = rest * (1 + v_lo / C)
    hi = rest * (1 + v_hi / C)
    mask = (w >= lo) & (w <= hi)
    if mask.sum() == 0 or valid[mask].mean() < 0.90 or y is None:
        return np.nan
    w0 = np.concatenate(([lo], w[mask & valid], [hi]))
    return np.trapezoid(np.interp(w0, w[valid], y[valid]) - 1, w0)


def spectral_indices(spectrum, factor, shift=0.0):
    wave, signal, valid = spectrum
    x = wave / factor
    y = smooth(x, signal, valid)
    h = normalize(x, y, valid, [(6537, 6545), (6589, 6597)])
    ha0 = ALPHA * (1 + shift / C)
    b = integrate(x, h, valid, ha0, -350, -100)
    r = integrate(x, h, valid, ha0, 100, 350)
    he = normalize(x, y, valid, [(6668, 6673), (6683, 6688)])
    li = normalize(x, y, valid, [(6699, 6704), (6711, 6715)])
    he_eq = integrate(x, he, valid, HELIUM, -100, 100)
    li_eq = -integrate(x, li, valid, LITHIUM, -65, 65)
    stats = {"blue": b, "red": r, "wing": b + r, "he": he_eq, "li": li_eq}
    velocity = C * (x / ha0 - 1)
    return stats, (velocity, h)
