"""Recheck the time conversion, nearest intervals and a positive image-index control."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
import io
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
import requests

ROOT = Path(__file__).resolve().parent
iers.conf.auto_download = False
CONTROL = ("https://irsa.ipac.caltech.edu/SIA?POS=circle+234.276+-19.143+0.0034"
           "&RESPONSEFORMAT=CSV&TIME=57963+57968")


def image_control(fetch):
    """Same field and radius in the last known NEOWISE visit before the K2 dips."""
    src = pd.read_csv(ROOT / "neowise.csv")
    src = src[src.mjd.between(57963, 57968)]
    ids = {f"{r.scan_id}_{r.frame_num:03}" for r in src.itertuples()}
    saved = pd.read_csv(ROOT / "control.csv")
    if fetch:
        r = requests.get(CONTROL, timeout=90)
        r.raise_for_status()
        data = pd.DataFrame([row for row in csv.DictReader(io.StringIO(r.text))
                             if row["dataproduct_subtype"] == "science"])
        data = data[["obs_id", "energy_bandpassname", "t_min", "t_max"]]
        data[["t_min", "t_max"]] = data[["t_min", "t_max"]].astype(float)
        data = data.sort_values(["obs_id", "energy_bandpassname"]).reset_index(drop=True)
        pd.testing.assert_frame_equal(data, saved, atol=1e-8, rtol=0)
    assert len(saved) == 52 and saved.obs_id.nunique() == 26
    assert all(set(g.energy_bandpassname) == {"W1", "W2"} for _, g in saved.groupby("obs_id"))
    assert len(ids) == 24 and ids < {name[3:] for name in saved.obs_id}
    print("SIA positive control: 26 frame sets, 24 also in the source list")


def check():
    # Use Astropy's light travel time implementation and all detections, duplicates included.
    k = pd.read_csv(ROOT / "../../smear/events.csv")
    v = pd.read_csv(ROOT / "intervals.csv")
    n = pd.read_csv(ROOT / "neowise.csv")
    t = Time(n.mjd.values, scale="utc", format="mjd", location=EarthLocation(0, 0, 0, unit="m"))
    corrected = (t.tdb + t.light_travel_time(SkyCoord(234.276, -19.143, unit="deg"))).jd
    for event, result in zip(k.itertuples(), v.itertuples(), strict=True):
        dt = abs(corrected - (2454833.0 + event.bkjd)) - event.duration_hours/48 - 3.85/86400
        assert dt.min() > 15/1440 and abs(dt.min() - result.gap_d) < 1e-8
        assert n.scan_id[dt.argmin()] == result.nearest_scan
    print(len(v), "dip gaps checked independently")
    p = pd.read_csv(ROOT / "pointings.csv")
    catalog = pd.read_csv(ROOT / "../../floor/target.csv", usecols=["mjd", "run"])
    scans = catalog.mjd
    s = pd.read_csv(ROOT / "comparison.csv")
    assert len(scans) == 316 and len(p) == 102 and len(s) == 14
    assert set(p.star) == {"LHS"} and not p.inferred.any()
    for key, group in p.groupby("key"):
        gaps = [min(abs(t-r.start), abs(t-r.end)) if t < r.start or t > r.end else 0
                for r in group.itertuples() for t in scans]
        assert min(gaps) > 15/1440
        assert abs(min(gaps) - s.loc[s.key == key, "gap_d"].item()) < 1e-9
    print(len(scans) * len(p), "HEASARC time pairs checked")
    omc = p[p.mission == "intscw"]
    positive = omc[omc.extra.astype(float) > 0]
    early = catalog[catalog.run != "neo"].mjd
    assert len(positive) == 42 and len(early) == 27
    for series, rows in [(scans, positive), (early, p)]:
        nearest = min(max(0, t-r.end, r.start-t) for r in rows.itertuples() for t in series)
        print(len(series), "scans vs", len(rows), "records, nearest gap (days)", nearest)
        assert abs(nearest - 10.513860888) < 1e-8
    verified = 0
    for row in pd.read_csv(ROOT / "queries.csv").itertuples():
        name = row.key + "-" + sha256(row.url.encode()).hexdigest()[:10]
        path = ROOT / "scratch" / name
        if path.exists():
            assert sha256(path.read_bytes()).hexdigest() == row.sha256
            verified += 1
    print("Cached raw query hashes checked:", verified)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--refresh-control", action="store_true", help="also check the live SIA response")
    image_control(parser.parse_args().refresh_control)
    check()
