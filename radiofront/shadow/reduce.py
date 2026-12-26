"""Read the nominal timing solutions and initial fluxes, before TOA-level cuts."""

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

STARS = ("B1855+09", "J0740+6620", "J1614-2230", "J1909-3744")
KEYS = ["ELONG", "ELAT", "PB", "PBDOT", "SINI", "M2", "A1", "EPS1", "EPS2", "TASC"]
ARCHIVE = "NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz"
DIGEST = "91476bf20d4c8baa9f5ad39c6e114b581478a5a7e269876489cafc8f62c5708f"


def elements(content):
    params = {
        line.split()[0]: line.split()[1:]
        for line in content.splitlines()
        if line.strip()
    }
    assert params["BINARY"][0] == "ELL1"
    if "PBDOT" not in params:
        params["PBDOT"] = ["0"]
    return [params[k][0] for k in KEYS] + [params["SINI"][-1]]


def observations(content):
    groups = defaultdict(list)
    for line in content.splitlines():
        if line.startswith(("MODE", "FORMAT")) or not line.strip():
            continue
        row = line.split()
        flags = dict(zip(row[5::2], row[6::2], strict=True))
        key = (row[0], flags["-subint"])
        groups[key].append(
            (
                float(row[2]),
                float(flags["-tobs"]),
                int(flags["-chan"]),
                float(flags["-flux"]),
                float(flags["-fluxe"]),
            )
        )
    for key in sorted(groups):
        block = np.array(groups[key])
        assert np.ptp(block[:, 1]) == 0 and len(set(block[:, 2])) == len(block)
        yield (*key, np.median(block[:, 0]), block[0, 1], block[:, 3:])


def replay():
    file = source(16051178, ARCHIVE, DIGEST)
    par, channels = {}, {}
    with tarfile.open(file, mode="r|gz") as archive:
        for record in archive:
            part = Path(record.name)
            if (
                part.parent.name == "par"
                and part.name.endswith(".nb.par")
                and "narrowband" in part.parts
            ):
                name = part.name.split("_")[0]
                if name in STARS:
                    assert name not in par
                    par[name] = elements(archive.extractfile(record).read().decode())
            if part.parent.name != "initial" or not part.name.endswith(".nb.tim"):
                continue
            star, band, backend = part.name.split(".")[:3]
            if star not in STARS:
                continue
            expected = (
                ("430", "L-wide") if star == STARS[0] else ("Rcvr_800", "Rcvr1_2")
            )
            if (
                backend != ("PUPPI" if star == STARS[0] else "GUPPI")
                or band not in expected
            ):
                continue
            channels[(star, expected.index(band))] = list(
                observations(archive.extractfile(record).read().decode())
            )
    assert len(par) == 4 and len(channels) == 8
    with (HERE / "elements.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["star", *KEYS, "sini_sigma"])
        for name in STARS:
            writer.writerow([name, *par[name]])
    rows = []
    values = []
    idx = 0
    for (name, band), group in sorted(channels.items()):
        for fname, sub, mjd, duration, flux in group:
            rows.append((name, band, fname, sub, mjd, duration, idx, len(flux)))
            idx += len(flux)
            values.append(flux)
    with io.StringIO(newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["star", "high", "raw", "sub", "mjd", "duration", "start", "count"]
        )
        writer.writerows(rows)
        (HERE / "integrations.csv.gz").write_bytes(
            gzip.compress(stream.getvalue().encode(), mtime=0)
        )
    np.savez_compressed(HERE / "channels.npz", flux_sigma=np.concatenate(values))
    print(len(rows), "integrations and", idx, "measurements")


if __name__ == "__main__":
    replay()
