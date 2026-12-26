"""Read the GILDAS vector staircase from each page of Yang's electronic appendix."""

import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source

PDF = "Appendix-408spectra.pdf"
DIGEST = "a37e8bd524e369ef1bd6992528f16cfaee0c2d595ec830fab086883090a36406"
FREQUENCY = np.array(
    [84.521169, 95.169463, 104.300414, 85.5, 86.6, 86.9, 104.1, 107, 108]
)
PAGES = 408
LINES = len(FREQUENCY)


def paths(pdf, page):
    out = subprocess.check_output(
        ["pdftocairo", "-f", str(page), "-l", str(page), "-svg", str(pdf), "-"]
    )
    parser = ET.XMLParser()
    root = ET.fromstring(out, parser=parser)
    for path in root.findall(".//{*}path"):
        if path.get("stroke") != "rgb(0%, 0%, 0%)":
            continue
        d = path.get("d", "")
        if len(d) < 500:
            continue
        if not re.fullmatch(r"[ML 0-9.\-]+", d):
            continue
        v = np.fromstring(d.replace("M", " ").replace("L", " "), sep=" ").reshape(-1, 2)
        x, y = v.T
        if x[0] - x[-1] < 1800 or x[0] - x[-1] > 2020 or np.any(np.diff(x) > 0):
            continue
        if np.any((np.diff(x) != 0) & (np.diff(y) != 0)):
            continue
        col = int(np.argmin(abs(x[0] - np.array([2595, 5430, 8264]))))
        row = int(np.argmin(abs(np.median(y) - np.array([3180, 2040, 910]))))
        yield 3 * col + row, x, y


def decode(x, y, band):
    # The outermost bins may be clipped. Each inner run spans an integer number of bins.
    horizontal = np.flatnonzero(np.diff(x) < 0)
    if len(horizontal) < 12:
        return None
    inner = horizontal[1:-1]
    widths = x[inner] - x[inner + 1]
    pitch = np.median(widths)
    bins = np.rint(widths / pitch).astype(int)
    if np.min(bins) < 1:
        return None
    edges = np.r_[x[inner], x[inner[-1] + 1]]
    index = np.r_[0, np.cumsum(bins)]
    rate, offset = np.polyfit(index, edges, 1)
    error = np.max(np.abs(edges - rate * index - offset)) / abs(rate)
    levels = np.repeat(y[inner], bins)[::-1]
    if error > 0.1 or len(levels) < 71 or len(levels) > 128:
        return None
    # Compare against a 60 km/s plot window. Only channel indices enter the search.
    inferred_mhz = -rate / 1984.25 * 60 / (299792.458) * FREQUENCY[band] * 1000
    return levels, rate, error, inferred_mhz


def run():
    pdf = source(7442831, PDF, DIGEST)
    values = np.full((PAGES, LINES, 128), np.nan, dtype=np.float32)
    rows = []
    for page in range(1, PAGES + 1):
        traces = {}
        for band, x, y in paths(pdf, page):
            traces.setdefault(band, []).append((x, y))
        for band in range(LINES):
            info = {"page": page, "band": band, "GHz": FREQUENCY[band]}
            if len(traces.get(band, [])) != 1:
                rows.append(
                    {**info, "state": "missing" if band not in traces else "multiple"}
                )
                continue
            x, y = traces[band][0]
            line = decode(x, y, band)
            if line is None:
                rows.append({**info, "state": "grid"})
                continue
            levels, rate, error, mhz = line
            values[page - 1, band, : len(levels)] = levels
            rows.append(
                {
                    **info,
                    "state": "ok",
                    "n": len(levels),
                    "step": -rate,
                    "max_error": error,
                    "MHz": mhz,
                }
            )
        if page % 50 == 0:
            print(page, flush=True)
    table = pd.DataFrame(rows)
    print(pd.crosstab(table.band, table.state))
    print(table.groupby("band").MHz.agg(["min", "median", "max"]))
    table.to_csv(
        HERE / "grid.csv.gz",
        index=False,
        float_format="%.9g",
        compression={"method": "gzip", "mtime": 0},
    )
    np.savez_compressed(HERE / "profiles.npz", traces=values)


if __name__ == "__main__":
    run()
