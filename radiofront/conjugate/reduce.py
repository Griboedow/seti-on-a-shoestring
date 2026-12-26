"""Reported components of the 22 GHz water line in WX Ser."""

import hashlib
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
NAME = "apjsad7d80t4_mrt.txt"
SOURCE = "https://content.cld.iop.org/journals/0067-0049/275/2/20/revision1/" + NAME
DIGEST = "a2253c51e0f9f8b4a3286b024073dcfe8cf37cbfe732bee74b0bdf9ffbf0c49b"
FIELDS = {
    "epoch": (0, 2),
    "date": (3, 9),
    "phase": (10, 15),
    "rms": (52, 57),
    "flux_B4": (16, 20),
    "flux_B3": (21, 24),
    "flux_B1": (31, 35),
    "flux_R2": (41, 45),
    "v_B4": (58, 62),
    "v_B3": (63, 67),
    "v_B1": (72, 75),
    "v_R2": (80, 83),
    "flux_B2": (25, 30),
    "flux_R1": (36, 40),
    "v_B2": (68, 71),
    "v_R1": (76, 79),
}


def original():
    path = HERE.parent / "scratch" / NAME
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        r = requests.get(SOURCE, timeout=(15, 60))
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest() != DIGEST:
            raise ValueError("Unexpected machine-readable table")
        path.write_bytes(r.content)
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Cached table checksum mismatch")
    return path


def reduce():
    d = pd.read_fwf(
        original(),
        colspecs=list(FIELDS.values()),
        names=list(FIELDS),
        skiprows=28,
        dtype={"date": str},
    )
    d.date = pd.to_datetime(d.date, format="%y%m%d")
    assert d.epoch.tolist() == list(range(1, 51)) and d.date.is_monotonic_increasing
    for key in ["B1", "B2", "B3", "B4", "R1", "R2"]:
        assert (d["flux_" + key].isna() == d["v_" + key].isna()).all()
    d.to_csv(HERE / "water.csv", index=False)


if __name__ == "__main__":
    reduce()
