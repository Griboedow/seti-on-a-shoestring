"""Freeze coordinates and control lists using only stellar catalog metadata."""

from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
RELAY = ROOT.parent / "relay"
TARGET = 5792202
SOURCE = ROOT.parent / "nodes" / "test" / "k27_coefficients.csv"
QUERY = """SELECT kepid,ra,dec,kepmag,st_delivname,st_quarters,nkoi,ntce FROM keplerstellar WHERE ra BETWEEN 291.8 AND 292.7 AND dec BETWEEN 40.75 AND 41.42"""


def distance(frame):
    ra, dec = np.deg2rad([292.23676, 41.08588])
    a, d = np.deg2rad(frame[["ra", "dec"]].to_numpy().T)
    hav = (
        np.sin((d - dec) / 2) ** 2 + np.cos(d) * np.cos(dec) * np.sin((a - ra) / 2) ** 2
    )
    return np.rad2deg(2 * np.arcsin(np.sqrt(hav))) * 60


def cohort():
    SCR.mkdir(exist_ok=True)
    file = SCR / "stellar.csv"
    if not file.exists():
        r = requests.get(
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            params={"query": QUERY, "format": "csv"},
            timeout=90,
        )
        r.raise_for_status()
        assert r.content.startswith(b"kepid")
        file.write_bytes(r.content)
    stellar = pd.read_csv(file, dtype={"st_quarters": str})
    d = stellar[stellar.st_delivname == "q1_q17_dr25_stellar"].copy()
    d["arcmin"] = distance(d)
    m = float(d[d.kepid == TARGET].kepmag.iloc[0])
    assert m == 15.855
    local = d[
        d.st_quarters.str[9].eq("1")
        & d.st_quarters.str[14].eq("1")
        & (d.nkoi == 0)
        & (d.ntce == 0)
        & (d.arcmin >= 1.0)
        & ((d.kepmag - m).abs() <= 0.8)
    ]
    near = local.sort_values(["arcmin", "kepid"]).head(72).copy()
    assert len(near) == 72
    # The second set is independent of the dedicated two-quarter downloads.
    hosts = (
        pd.read_csv(RELAY / "planets.csv")
        .drop_duplicates("kepid")[["kepid", "ra", "dec"]]
        .copy()
    )
    hosts["arcmin"] = distance(hosts)
    adjacent = hosts[(hosts.arcmin <= 20) & (hosts.kepid != TARGET)].sort_values(
        ["arcmin", "kepid"]
    )
    distant = hosts[hosts.arcmin > 60].sort_values("kepid").head(64)
    result = pd.concat(
        [
            near.assign(group="local"),
            adjacent.assign(group="near_relay"),
            distant.assign(group="far_relay"),
        ],
        ignore_index=True,
    )
    assert result.kepid.is_unique
    return result[
        [
            "group",
            "kepid",
            "ra",
            "dec",
            "arcmin",
            "kepmag",
            "st_quarters",
            "nkoi",
            "ntce",
        ]
    ]


if __name__ == "__main__":
    d = cohort()
    d.to_csv(
        ROOT / "cohort.csv", index=False, float_format="%.11g", lineterminator="\n"
    )
    print(d.groupby("group").arcmin.agg(["size", "min", "max"]))
