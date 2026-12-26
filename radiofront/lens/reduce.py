"""Reduce clean wideband NANOGrav DM and flux records to paired visits."""

import csv
import gzip
import io
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source

ARCHIVE = "NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz"
DIGEST = "91476bf20d4c8baa9f5ad39c6e114b581478a5a7e269876489cafc8f62c5708f"
EXCLUDE = {"J1713+0747", "B1855+09", "J1909-3744", "J1614-2230", "J0740+6620"}
BANDS = {
    "A430": ("430_PUPPI", "L-wide_PUPPI"),
    "A1500": ("L-wide_PUPPI", "S-wide_PUPPI"),
    "G820": ("Rcvr_800_GUPPI", "Rcvr1_2_GUPPI"),
}
KEYS = ["tobs", "nchx", "fratio", "bw", "flux_ref_freq", "pp_dm", "pp_dme", "flux"]
COLUMNS = [
    "mjd",
    "duration",
    "channels",
    "ratio",
    "bw",
    "reference",
    "dm",
    "sigma",
    "flux",
]


def read_band(text):
    bands = defaultdict(dict)
    for line in text.splitlines():
        if line.startswith(("C ", "FORMAT", "MODE")) or not line.strip():
            continue
        row = line.split()
        if "-f" not in row:
            continue
        band = row[row.index("-f") + 1]
        if not any(band in k for k in BANDS.values()):
            continue
        data = tuple(float(row[row.index("-" + k) + 1]) for k in KEYS)
        duration, count, ratio, bw, freq, _, sigma, flux = data
        mjd = float(row[2])
        if not np.isfinite((mjd, *data)).all():
            continue
        if (
            duration < 120
            or count < 8
            or ratio < 1.035
            or min(bw, freq, sigma, flux) <= 0
        ):
            continue
        old = bands[band].get(int(mjd))
        if old is None or (-duration, mjd) < (-old[1], old[0]):
            bands[band][int(mjd)] = (mjd, *data)
    return bands


def visits(bands, case):
    low, high = BANDS[case]
    near = sorted(
        (abs(t[0] - u[0]), t, u)
        for t in bands[low].values()
        for u in bands[high].values()
        if abs(t[0] - u[0]) <= 7
    )
    used = [set(), set()]
    matches = []
    for _, a, b in near:
        if a[0] in used[0] or b[0] in used[1]:
            continue
        matches.append(((a[0] + b[0]) / 2, a, b))
        used[0].add(a[0])
        used[1].add(b[0])
    last = -np.inf
    paired = []
    for center, a, b in sorted(matches):
        if center - last >= 10:
            paired.append((*a, *b))
            last = center
    return paired


def reduce():
    pairs = {}
    with tarfile.open(source(16051178, ARCHIVE, DIGEST), mode="r|gz") as tar:
        for member in tar:
            if "/wideband/tim/" not in member.name or not member.name.endswith(
                ".wb.tim"
            ):
                continue
            star = Path(member.name).name.split("_")[0]
            if star.endswith(("ao", "gbt")) or star in EXCLUDE:
                continue
            bands = read_band(tar.extractfile(member).read().decode())
            for case in sorted(BANDS):
                matches = visits(bands, case)
                if len(matches) >= 36:
                    pairs[(star, case)] = matches
    out = io.StringIO()
    table = csv.writer(out, lineterminator="\n")
    table.writerow(
        ["star", "pair", *[str(j) + "_" + x for j in (0, 1) for x in COLUMNS]]
    )
    for (star, case), matches in sorted(pairs.items()):
        table.writerows((star, case, *row) for row in matches)
    (HERE / "visits.csv.gz").write_bytes(
        gzip.compress(out.getvalue().encode(), mtime=0)
    )
    print(
        len(pairs),
        "pairs with at least 36 visits,",
        sum(map(len, pairs.values())),
        "visits",
    )


if __name__ == "__main__":
    reduce()
