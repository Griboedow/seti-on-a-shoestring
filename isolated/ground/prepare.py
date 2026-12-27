"""Reconcile IRSA clocks and normalize each source / filter independently."""

import numpy as np
import pandas as pd
from acquire import ROOT, SCR, STARS
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
PALOMAR = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
GZ = {"method": "gzip", "mtime": 0}


def normalize(tic):
    ra, dec = STARS[tic]
    raw = pd.read_csv(SCR / f"{tic}.csv")
    d = raw[raw.filtercode.isin(["zg", "zr"])].copy()
    d["offset"] = np.hypot((d.ra - ra) * np.cos(np.deg2rad(dec)), d.dec - dec) * 3600
    d["band"] = d.filtercode.str[1]
    d["tic"] = tic
    d["state"] = np.select(
        [
            d.offset > 1.5,
            d.catflags != 0,
            ~((d.mag > 12.5) & (d.mag < 21) & (d.magerr > 0) & (d.magerr <= 0.1)),
        ],
        ["separation", "flag", "quality"],
        default="used",
    )
    clean = d[d.state == "used"].groupby("oid").size()
    d.loc[(d.state == "used") & ~d.oid.isin(clean[clean >= 30].index), "state"] = "baseline"
    dup = d[d.state == "used"].sort_values("offset")
    d.loc[dup[dup.duplicated("expid")].index, "state"] = "duplicate"
    # IRSA HJD already refers to the midpoint. MJD usually labels shutter opening.
    t = Time(d.mjd.to_numpy(), format="mjd", scale="utc", location=PALOMAR)
    pos = SkyCoord(ra, dec, unit="deg")
    helio = (t.utc + t.light_travel_time(pos, kind="heliocentric")).jd
    dt = (d.hjd.to_numpy() - helio) * 86400
    half = d.exptime.to_numpy() / 2
    print(tic, "HJD correction relative to raw MJD", np.percentile(dt, [0, 50, 100]), flush=True)
    choice = 0 if abs(np.median(dt)) < 1 else half
    assert np.max(abs(dt - choice)) < 1
    mid = Time(d.mjd.to_numpy() + choice / 86400, format="mjd", scale="utc", location=PALOMAR)
    d["bjd"] = (mid.tdb + mid.light_travel_time(pos)).jd
    d["night"] = np.floor(mid.utc.mjd - 0.5).astype(int)
    use = d[d.state == "used"]
    bases = use.groupby("oid").mag.median()
    flux = 10 ** (-0.4 * (d.mag - d.oid.map(bases)))
    d["loss"] = 1 - flux
    scale = (
        d[d.state == "used"]
        .groupby("oid")
        .loss.agg(lambda a: 1.4826 * np.median(abs(a - np.median(a))))
    )
    d["noise"] = np.maximum(0.01, np.maximum(d.oid.map(scale), np.log(10) / 2.5 * d.magerr * flux))
    print(tic, d.groupby(["band", "state"]).size().to_dict(), flush=True)
    print(
        d[(d.state == "used")]
        .groupby("band")
        .agg(n=("bjd", "size"), peak=("loss", "max"), sigma=("noise", "median"))
    )
    keep = [
        "tic",
        "oid",
        "expid",
        "field",
        "band",
        "ra",
        "dec",
        "mjd",
        "hjd",
        "exptime",
        "mag",
        "magerr",
        "catflags",
        "chi",
        "sharp",
        "filefracday",
        "ccdid",
        "qid",
        "offset",
        "state",
        "bjd",
        "night",
        "loss",
        "noise",
    ]
    return d[keep].sort_values("bjd")


if __name__ == "__main__":
    for tic in STARS:
        if (SCR / f"{tic}.csv").exists():
            normalize(tic).to_csv(ROOT / f"ztf_{tic}.csv.gz", index=False, compression=GZ)
