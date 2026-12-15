"""ESO ObsCore timestamps for Mon-1144. No spectra requested or opened here."""

import io

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from schedule import ROOT, SCR

TAP = "https://archive.eso.org/tap_obs/sync"
SQL = (
    "SELECT TOP 100 target_name,instrument_name,obs_id,t_min,t_max,s_ra,s_dec,em_min,em_max,em_res_power,"
    "obs_publisher_did,obs_collection,access_format,access_url,calib_level FROM ivoa.ObsCore WHERE "
    "1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',100.09620,9.46176,0.00833)) "
    "AND t_min>55898 AND t_min<55990 AND dataproduct_type='spectrum' ORDER BY t_min"
)
MON = "CSIMon-001144"


def exposures():
    SCR.mkdir(parents=True, exist_ok=True)
    file = SCR / "mon1144_meta.csv"
    if not file.exists():
        r = requests.get(
            TAP,
            params={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "QUERY": SQL,
                "FORMAT": "csv",
            },
            timeout=40,
        )
        r.raise_for_status()
        assert r.content.startswith(b"target_name,")
        file.write_bytes(r.content)
    all_obs = pd.read_csv(io.BytesIO(file.read_bytes()))
    keep = (
        (all_obs.target_name == "223971231")
        & (all_obs.obs_collection == "GIRAFFE")
        & (all_obs.calib_level == 2)
    )
    s = all_obs[keep].sort_values("t_min").reset_index(drop=True).copy()
    assert len(s) == 21 and s.obs_publisher_did.is_unique
    assert (
        (s.em_res_power == 17000).all()
        and (s.em_min < 656e-9).all()
        and (s.em_max > 671e-9).all()
    )
    s["archive_id"] = s.obs_publisher_did.str.split("?", regex=False).str[-1]
    s["utc_day"] = s.t_min.astype(int)
    s["seconds"] = (s.t_max - s.t_min) * 86400
    return s


def hmjd(mjd):
    iers.conf.auto_download = False
    iers.conf.auto_max_age = None
    loc = EarthLocation.from_geodetic(-70.404 * u.deg, -24.627 * u.deg, 2635 * u.m)
    target = SkyCoord(100.096208 * u.deg, 9.461749 * u.deg)
    t = Time(mjd, format="mjd", scale="utc", location=loc)
    return t.utc.mjd + t.light_travel_time(
        target, "heliocentric", ephemeris="builtin"
    ).to_value(u.day)


def timeline():
    s = exposures()
    s["hstart"] = hmjd(s.t_min.to_numpy())
    s["hend"] = hmjd(s.t_max.to_numpy())
    s["hmid"] = (s.hstart + s.hend) / 2
    evt = pd.concat(
        [pd.read_csv(ROOT / f"{h}_events.csv") for h in ("early", "reserve")]
    )
    evt = evt[evt.mon == MON].sort_values("hmjd")
    assert len(evt) == 4
    active = evt.loc[evt.u >= 0.02, "hmjd"].item()
    s["from_rise_h"] = (s.hmid - active) * 24
    s["nearest_dip"] = s.hmid.apply(lambda t: min(evt.hmjd, key=lambda v: abs(v - t)))
    s["from_dip_h"] = (s.hmid - s.nearest_dip) * 24
    s["coeval"] = s.hmid.between(55898.8, 55928.0, inclusive="left")
    s["focus"] = s.obs_id == "591549"
    cols = [
        "archive_id",
        "obs_id",
        "utc_day",
        "seconds",
        "t_min",
        "t_max",
        "hstart",
        "hmid",
        "hend",
        "coeval",
        "nearest_dip",
        "from_dip_h",
        "from_rise_h",
        "focus",
    ]
    s[cols].to_csv(
        ROOT / "spectral_times.csv",
        index=False,
        float_format="%.13g",
        lineterminator="\n",
    )
    print(s[cols][s.coeval].to_string(index=False))
    for t in evt.hmjd:
        i = np.abs(s.hmid - t).argmin()
        print(t, s.obs_id[i], round((s.hmid[i] - t) * 24, 3), "hours")


if __name__ == "__main__":
    timeline()
