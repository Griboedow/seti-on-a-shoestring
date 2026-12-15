"""Approximate low-resolution absorption shapes from public VPL/PNNL plots.

Each plot is a JPEG and is used only as a shape proxy. Values are digitized
along the plotted lines without altering the source images. Resolved line
strengths and the area under unresolved lines are not reliable measurements.
"""
from functools import lru_cache

import numpy as np
from PIL import Image
from scipy.integrate import cumulative_trapezoid

from acquire import CACHE

# Axis calibration from labeled pixel tick marks. Vertical endpoint values
# use 10^-21 cm^2 per molecule. All horizontal units are microns.
# file, molecule, first tick, tick increment, tick count, zero row, high row, high value
CALIBRATION = [
    ("dms33-36mu", "DMS", 3.30, .05, 7, 93, 17, 300),
    ("dms68-78mu", "DMS", 6.80, .20, 6, 92, 6, 250),
    ("dms90-150mu", "DMS", 9., 1., 7, 93, 23, 30),
    ("ch43_15-3_45microns", "CH4", 3.15, .05, 7, 93, 19, 1500),
    ("ch47_2-8_2", "CH4", 7.20, .20, 6, 92, 21, 600),
    ("c2h632-35mu", "C2H6", 3.25, .05, 6, 93, 6, 2000),
    ("c2h662-76mu", "C2H6", 6.20, .20, 8, 93, 12, 80),
    ("c2h431-34mu", "C2H4", 3.10, .05, 7, 92, 9, 300),
    ("c2h467-72mu", "C2H4", 6.70, .10, 6, 92, 3, 100),
    ("c2h490-120mu", "C2H4", 9., .50, 7, 93, 20, 1500),
]


@lru_cache(maxsize=None)
def curves(species, trace="median"):
    result = []
    for name, molecule, first, step, count, zero, top, height in CALIBRATION:
        if molecule != species:
            continue
        with Image.open(CACHE / (name + ".jpg")) as image:
            pix = np.asarray(image.convert("L"))
        assert pix.shape == (122, 644)
        axis = np.argmax((pix[:, :61] < 100).sum(axis=0))
        ticks = np.where((pix[95:102] < 100).sum(axis=0) >= 5)[0]
        assert len(ticks) == count
        labels = first + step * np.arange(len(ticks))
        slope, origin = np.polyfit(ticks, labels, 1)
        assert np.max(abs(ticks * slope + origin - labels)) < .8 * slope
        x = np.arange(axis + 2, 640)
        mask = pix[:94, x] < 120
        # Ignore plot titles in the two corners. The trace is near its
        # baseline here. Ignore the first couple of pixels at the y axis.
        if molecule == "CH4":
            mask[:28, x > 535] = False
        elif molecule == "DMS":
            mask[:22, x < 92] = False
        else:
            mask[:30, x < 106] = False
        measure = {"median": np.median, "upper": np.min, "lower": np.max}[trace]
        row = np.array([measure(np.where(valid)[0]) if valid.any() else np.nan for valid in mask.T])
        valid = np.isfinite(row)
        assert valid.mean() > .96
        y = np.interp(x, x[valid], row[valid])
        sigma = np.maximum(0., zero - y) * height / (zero - top)
        result.append((x * slope + origin, sigma))
    if not result:
        raise KeyError(species)
    return result


@lru_cache(maxsize=None)
def primitive(species, scale=10., trace="median"):
    wave = np.arange(2.75, 12.101, .0001)
    sigma = np.zeros(len(wave))
    for w, values in curves(species, trace):
        sigma = np.maximum(sigma, np.interp(wave, w, values, left=0., right=0.))
    depth = np.log1p(sigma / scale)
    return wave, cumulative_trapezoid(depth, wave, initial=0.)


def bands(x, half, species, scale=10., trace="median", stretch=1.):
    grid, integral = primitive(species, scale, trace)
    left = (x - half) / stretch
    right = (x + half) / stretch
    assert left.min() >= grid.min() and right.max() <= grid.max()
    return (np.interp(right, grid, integral) - np.interp(left, grid, integral)) / (right - left)


if __name__ == "__main__":
    for species in ["DMS", "CH4", "C2H6", "C2H4"]:
        for x, y in curves(species):
            print(species, "span", x[[0, -1]].round(3), "maximum at", round(x[y.argmax()], 4))
