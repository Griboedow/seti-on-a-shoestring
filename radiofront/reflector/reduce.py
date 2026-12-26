"""Preserve J1719's actual standard profiles, timing model and channel fit flags."""

import gzip
import io
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source

ARCHIVE = "NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz"
DIGEST = "91476bf20d4c8baa9f5ad39c6e114b581478a5a7e269876489cafc8f62c5708f"
STAR = "J1719-1438"
BANDS = ("Rcvr_800", "Rcvr1_2")
FIELDS = ("F0", "PB", "A1", "TASC", "ELONG", "ELAT", "EPS1", "EPS2")


def load():
    source_file = source(16051178, ARCHIVE, DIGEST)
    raw = {}
    with tarfile.open(source_file, "r|gz") as archive:
        for member in archive:
            root, name = (
                member.name.rsplit("/", 1) if "/" in member.name else ("", member.name)
            )
            if not name.startswith(STAR):
                continue
            if root.endswith(
                (
                    "/narrowband/alternate/tim/initial",
                    "/narrowband/par",
                    "/narrowband/template",
                )
            ):
                raw[name] = archive.extractfile(member).read()
    assert len(raw) == 5
    return raw


def run():
    data = load()
    text = next(v for k, v in data.items() if k.endswith(".par")).decode()
    params = {
        row.split()[0]: float(row.split()[1])
        for row in text.splitlines()
        if row.strip() and row.split()[0] in FIELDS
    }
    assert sorted(params) == sorted(FIELDS)
    profiles = []
    groups = []
    raw = []
    for band, receiver in enumerate(BANDS):
        base = f"{STAR}.{receiver}.GUPPI.15y.x"
        with fits.open(io.BytesIO(data[base + ".sum.sm"])) as ff:
            tab = ff["SUBINT"]
            assert tab.header["POL_TYPE"] == "IQUV"
            row = tab.data[0]
            I = row["DATA"][0, 0].astype(float) * row["DAT_SCL"][0] + row["DAT_OFFS"][0]
            assert I.shape == (2048,)
            profiles.append(I)
            params["nu" + str(band)] = float(row["DAT_FREQ"])
        visits = defaultdict(list)
        for line in data[base + ".nb.tim"].decode().splitlines():
            if line.startswith(("MODE", "FORMAT")) or not line.strip():
                continue
            v = line.split()
            flags = dict(zip(v[5::2], v[6::2], strict=True))
            assert flags["-nbin"] == "2048" and flags["-tmplt"] == base + ".sum.sm"
            values = [float(v[2])] + [
                float(flags["-" + k]) for k in ("tobs", "gof", "snr")
            ]
            visits[(v[0], int(flags["-subint"]))].append(values)
        for (fn, subint), rows in visits.items():
            a = np.asarray(rows)
            a = a[np.isfinite(a).all(axis=1) & (a[:, 2] > 0)]
            if len(a) < 20 or np.median(a[:, 1]) < 120:
                continue
            t, duration = np.median(a[:, :2], axis=0)
            groups.append(
                {
                    "band": band,
                    "file": fn,
                    "sub": subint,
                    "mjd": t,
                    "duration": duration,
                    "start": len(raw),
                    "n": len(a),
                }
            )
            raw.extend(a[:, 2:])
    inputs = pd.DataFrame(groups).sort_values(["band", "mjd"])
    print(len(inputs), "integrations", len(raw), "channels")
    (HERE / "integrations.csv.gz").write_bytes(
        gzip.compress(inputs.to_csv(index=False).encode(), mtime=0)
    )
    np.savez_compressed(
        HERE / "measurements.npz",
        gof_snr=np.asarray(raw),
        profiles=np.array(profiles),
        **params,
    )


if __name__ == "__main__":
    run()
