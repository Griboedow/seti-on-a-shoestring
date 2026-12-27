"""Test the frozen windows at Palomar, with no search over timing or color."""

import io
import time
from hashlib import sha256

import numpy as np
import pandas as pd
import requests
from acquire import HERE, SCR
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scan import SIGN

iers.conf.auto_download = False
URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
SAVED = [
    "oid",
    "expid",
    "mjd",
    "hjd",
    "exptime",
    "mag",
    "magerr",
    "catflags",
    "filtercode",
    "ra",
    "dec",
]
OFFSETS = (0, -60, -30, 30, 60)


def forecasts():
    data = (HERE / "forecast.csv").read_bytes()
    assert sha256(data).hexdigest() == (HERE / "forecast.sha256").read_text().split()[0]
    return pd.read_csv(io.BytesIO(data))


def query(tic, ra, dec):
    params = {"CIRCLE": f"{ra} {dec} {2 / 3600:.9f}", "TIME": "59510 60060", "FORMAT": "csv"}
    url = requests.Request("GET", URL, params=params).prepare().url
    path = SCR / f"cone_{tic}.csv"
    if not path.exists():
        time.sleep(1.0)
        r = requests.get(url, timeout=(20, 160))
        r.raise_for_status()
        assert b"mjd" in r.content[:500], r.text[:150]
        path.write_bytes(r.content)
    data = path.read_bytes()
    d = pd.read_csv(io.BytesIO(data), usecols=SAVED)[SAVED]
    d.insert(0, "tic", tic)
    return {
        "tic": tic,
        "ra": ra,
        "dec": dec,
        "url": url,
        "rows": len(d),
        "sha256": sha256(data).hexdigest(),
    }, d


def fetch():
    stars = pd.read_csv(HERE / "stars.csv.gz").set_index("tic")
    SCR.mkdir(exist_ok=True)
    records = []
    samples = []
    for tic in forecasts().tic.unique():
        star = stars.loc[tic]
        record, sample = query(tic, star.ra, star.dec)
        records.append(record)
        if len(sample):
            samples.append(sample)
        print(tic, record["rows"], flush=True)
    cones = pd.DataFrame(records, columns=["tic", "ra", "dec", "url", "rows", "sha256"])
    points = (
        pd.concat(samples, ignore_index=True) if samples else pd.DataFrame(columns=["tic", *SAVED])
    )
    cones.to_csv(HERE / "cones.csv", index=False)
    points.to_csv(HERE / "palomar.csv", index=False)
    return cones, points


def btjd(data, ra, dec):
    # Check the shutter convention against the archive's heliocentric times.
    palomar = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    pos = SkyCoord(ra, dec, unit="deg")
    t = Time(data.mjd.to_numpy(), format="mjd", scale="utc", location=palomar)
    delta = 86400 * (
        data.hjd.to_numpy() - (t.utc + t.light_travel_time(pos, kind="heliocentric")).jd
    )
    half = data.exptime.to_numpy() / 2
    correction = np.where(abs(delta) < 1, 0.0, half)
    assert np.max(abs(delta - correction)) < 1
    mid = Time(t.utc.mjd + correction / 86400, format="mjd", scale="utc", location=palomar)
    return (mid.tdb + mid.light_travel_time(pos)).jd - 2457000


def test(cones, points, events=None):
    visits = []
    summary = []
    for p in (forecasts() if events is None else events).itertuples():
        star = cones[cones.tic == p.tic].iloc[0]
        allpts = points[
            (points.tic == p.tic)
            & (points.catflags == 0)
            & (points.magerr > 0)
            & (points.magerr <= 0.05)
            & points.filtercode.isin(["zg", "zr"])
            & np.isfinite(points.mag)
        ].copy()
        if len(allpts):
            offset = (
                np.hypot(
                    (allpts.ra - star.ra) * np.cos(np.radians(star.dec)), allpts.dec - star.dec
                )
                * 3600
            )
            allpts = allpts[offset <= 2].copy()
        if len(allpts):
            allpts["t"] = btjd(allpts, star.ra, star.dec)
            allpts["night"] = np.floor(allpts.mjd - 0.5).astype(int)
        for dt in OFFSETS:
            lo = p.start + dt
            mid = lo + p.width / 2
            counts = []
            for oid, d in allpts.groupby("oid"):
                assert d.filtercode.nunique() == 1
                ref = d[
                    (abs(d.t - mid) <= 180)
                    & ~d.t.between(2769.88, 2796.25)
                    & ~d.t.between(lo, lo + p.width)
                ]
                m = ref.groupby("night").mag.median()
                if len(m) < 20:
                    continue
                scatter = 1.4826 * abs(m - m.median()).median()
                inwin = d[(d.t >= lo) & (d.t < lo + p.width)]
                for night, g in inwin.groupby("night"):
                    delta = SIGN[p.sign] * (g.mag.median() - m.median())
                    err = max(scatter, 0.015, g.magerr.median())
                    sense = int(np.sign(delta)) if abs(delta) >= max(0.06, 3 * err) else 0
                    counts.append((night, sense))
                    visits.append(
                        {
                            "kind": p.kind,
                            "tic": p.tic,
                            "sign": p.sign,
                            "offset": dt,
                            "oid": oid,
                            "band": g.filtercode.iloc[0],
                            "night": night,
                            "nref": len(m),
                            "n": len(g),
                            "t": g.t.median(),
                            "ref": m.median(),
                            "mag": g.mag.median(),
                            "delta": delta,
                            "error": err,
                            "sense": sense,
                        }
                    )
            n = len({night for night, k in counts})
            yes = len({night for night, k in counts if k == 1})
            no = len({night for night, k in counts if k == -1})
            summary.append(
                {
                    "kind": p.kind,
                    "tic": p.tic,
                    "sign": p.sign,
                    "offset": dt,
                    "nights": n,
                    "support": yes,
                    "opposite": no,
                    "match": yes >= 2 and no == 0,
                }
            )
    return pd.DataFrame(
        summary, columns=["kind", "tic", "sign", "offset", "nights", "support", "opposite", "match"]
    ), pd.DataFrame(
        visits,
        columns=[
            "kind",
            "tic",
            "sign",
            "offset",
            "oid",
            "band",
            "night",
            "nref",
            "n",
            "t",
            "ref",
            "mag",
            "delta",
            "error",
            "sense",
        ],
    )


if __name__ == "__main__":
    tests, nights = test(*fetch())
    tests.to_csv(HERE / "tests.csv", index=False)
    nights.to_csv(HERE / "nights.csv", index=False)
    print(tests[tests.offset == 0].to_string(index=False))
