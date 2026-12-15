"""Compute exposure-center barycentric phases for the independent Spitzer visit."""

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.constants import c
from astropy.coordinates import SkyCoord
from astropy.time import Time

from orbit import DEC, RA, phase, phase_err
from retrieve import ROOT, SCRATCH


def positions():
    # Knots span the 2008 sequence. The last exposure extends 5 s beyond the last
    # start time. Linear interpolation or extrapolation over seconds is sufficient.
    mjd = [54760.895927, 54760.896783, 54760.897311, 54760.901091]
    times = Time(mjd, format="mjd", scale="utc")
    params = {
        "format": "text",
        "COMMAND": "'-79'",
        "OBJ_DATA": "'YES'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'VECTORS'",
        "CENTER": "'@0'",
        "REF_PLANE": "'FRAME'",
        "REF_SYSTEM": "'ICRF'",
        "OUT_UNITS": "'KM-S'",
        "VEC_TABLE": "'1'",
        "CSV_FORMAT": "'YES'",
        "TLIST": "'" + " ".join(f"{jd:.9f}" for jd in times.tdb.jd) + "'",
    }
    url = (
        requests.Request(
            "GET", "https://ssd.jpl.nasa.gov/api/horizons.api", params=params
        )
        .prepare()
        .url
    )
    (ROOT / "spitzer.url.txt").write_text(url + "\n")
    path = SCRATCH / "sst.txt"
    if not path.exists():
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    text = path.read_text()
    assert "Spitzer Space Telescope" in text and "Solar System Barycenter" in text
    lines = text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    xyz = np.array([[float(v) for v in x.split(",")[2:5]] for x in lines])
    jd = np.array([float(x.split(",")[0]) for x in lines])
    assert np.max(abs(jd - times.tdb.jd)) < 1e-7
    lt = (
        xyz @ SkyCoord(RA, DEC, unit="deg").cartesian.xyz.value / c.to_value(u.km / u.s)
    )
    pd.DataFrame(
        {
            "jd_tdb": jd,
            "x_km": xyz[:, 0],
            "y_km": xyz[:, 1],
            "z_km": xyz[:, 2],
            "lt_seconds": lt,
        }
    ).to_csv(ROOT / "spitzer_vectors.csv", index=False, float_format="%.16g")
    return jd, lt


def main():
    jd, light = positions()
    frames = pd.read_csv(ROOT.parent / "longwave" / "frames.csv")
    mid = frames.t_min.to_numpy() + frames.t_exptime.to_numpy() / 172800.0
    t = Time(mid, format="mjd", scale="utc").tdb.jd
    assert min(t) >= min(jd) - 0.0002 and max(t) <= max(jd) + 0.0002
    i = np.searchsorted(jd, t).clip(1, len(jd) - 1)
    lt = light[i - 1] + (light[i] - light[i - 1]) * (t - jd[i - 1]) / (
        jd[i] - jd[i - 1]
    )
    bjd = t + lt / 86400
    data = pd.DataFrame(
        {
            "frame": frames.access_url.str.split("/").str[-1],
            "band": frames.energy_bandpassname,
            "exposure_s": frames.t_exptime,
            "mjd_mid_utc": mid,
            "light_seconds": lt,
            "bjd_tdb": bjd,
            "phase": phase(bjd),
            "phase_sigma": phase_err(bjd),
        }
    )
    data.to_csv(ROOT / "spitzer.csv", index=False, float_format="%.15g")
    print(
        data.groupby(["band", "exposure_s"])
        .phase.agg(["min", "max", "size"])
        .to_string()
    )
    print("Phase sigma", data.phase_sigma.max())


if __name__ == "__main__":
    main()
