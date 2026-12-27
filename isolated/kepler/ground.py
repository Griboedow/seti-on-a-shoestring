"""Associate detected, clean, missing and rejected ZTF visits with actual frames."""

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from sources import QUADS, ROOT, save

iers.conf.auto_download = False
PALOMAR = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
C_AU_DAY = 173.144632674240
IDS = ["epic", "campaign"]
CODE = [*QUADS, "fid"]


def add_code(d):
    code = d.file.str.extract(r"ztf_(\d+)_z([gr])_c(\d+)_q(\d+)_dr24")
    code.columns = ["field", "fid", "ccdid", "qid"]
    code["fid"] = code.fid.map({"g": 1, "r": 2})
    return pd.concat([d, code.astype(int)], axis=1)


def timing(d):
    # Archive hmjd is heliocentric UTC. K2 time is barycentric TDB.
    jd, index = np.unique(d.obsjd + d.exptime / 172800, return_inverse=True)
    mid = Time(jd, format="jd", scale="utc", location=PALOMAR)
    loc = PALOMAR.get_gcrs_posvel(mid)[0].xyz.to_value("au")
    observer = loc + get_body_barycentric("earth", mid).xyz.to_value("au")
    helio = observer - get_body_barycentric("sun", mid).xyz.to_value("au")
    rays = SkyCoord(d.ra.to_numpy(), d.dec.to_numpy(), unit="deg").cartesian.xyz.value
    h = mid.mjd[index] + (rays * helio[:, index]).sum(axis=0) / C_AU_DAY
    b = mid.tdb.jd[index] - 2454833 + (rays * observer[:, index]).sum(axis=0) / C_AU_DAY
    return d.assign(hpred=h, bkjd=b)


def match():
    frames = pd.read_csv(ROOT / "frames.csv.gz")
    scheduled = pd.read_csv(ROOT / "scheduled.csv.gz")
    stars = pd.read_csv(ROOT / "stars.csv.gz")
    tiles = add_code(pd.read_csv(ROOT / "ztf_files.csv"))
    objects = add_code(pd.read_csv(ROOT / "objects.csv.gz"))
    points = pd.read_csv(ROOT / "detections.csv.gz")
    assert objects.oid.is_unique and not points.duplicated(["oid", "hmjd"]).any()
    d = scheduled.merge(frames, on=["pid", "campaign"], validate="m:1").merge(
        stars, on=IDS, validate="m:1"
    )
    d = timing(d.merge(tiles[[*CODE, "bytes"]], on=CODE, validate="m:1"))
    assert len(d) == len(scheduled)
    cols = IDS + CODE + ["oid", "distance", "clean", "median", "sigma"]
    obs = d.merge(objects[cols], on=IDS + CODE, how="left")
    obs["oid"] = obs.oid.fillna(-1).astype("int64")
    assert all(points.oid < 2**53)
    # A 3-second tolerance accommodates the DR24 clock's 0.864-second
    # granularity. Distinct visits to the same quadrant are much farther apart.
    obs = pd.merge_asof(
        obs.sort_values("hpred"),
        points.sort_values("hmjd"),
        by=[*IDS, "oid"],
        left_on="hpred",
        right_on="hmjd",
        direction="nearest",
        tolerance=3 / 86400,
    )
    obs["dt"] = 86400 * (obs.hmjd - obs.hpred)
    obs["state"] = np.select(
        [
            obs.infobits >= 33554432,
            obs.bytes.eq(0),
            obs.oid.eq(-1),
            obs.hmjd.isna(),
            obs["flags"].ne(0),
            ~((obs.err > 0) & (obs.err <= 0.1) & (obs.mag > 12.5) & (obs.mag < 21)),
            obs.clean < 30,
        ],
        ["frame", "file", "source", "epoch", "flag", "error", "baseline"],
        default="used",
    )
    # Among acceptable matches to a single exposure keep the closest to EPIC.
    obs["priority"] = obs.state.ne("used")
    resolved = (
        obs.sort_values(["priority", "distance", "oid"]).drop_duplicates([*IDS, "pid"]).copy()
    )
    assert len(resolved) == len(d) and not resolved.duplicated([*IDS, "expid"]).any()
    resolved = resolved.sort_values([*IDS, "pid"])
    visits = resolved[[*IDS, "pid", "state", "oid", "hmjd", "dt", "bkjd"]].copy()
    visits["dt"] = visits.dt.round(5)
    visits["bkjd"] = visits.bkjd.round(10)
    save(visits, "visits.csv.gz")
    print(pd.crosstab(visits.state, visits.campaign))
    print("predicted HJD errors in s", visits.dt.abs().describe().round(4).to_dict())
    print("ambiguous matches", len(obs) - len(d))


def data():
    visits = pd.read_csv(ROOT / "visits.csv.gz").query('state=="used"')
    objects = pd.read_csv(ROOT / "objects.csv.gz")
    points = pd.read_csv(ROOT / "detections.csv.gz")
    frames = pd.read_csv(ROOT / "frames.csv.gz")
    fields = ["oid", "median", "sigma", "distance"]
    obs = (
        visits.merge(objects[fields], on="oid", validate="m:1")
        .merge(points, on=[*IDS, "oid", "hmjd"], validate="1:1")
        .merge(frames[["pid", "expid", "obsjd", "fid"]], on="pid", validate="m:1")
    )
    assert len(obs) == len(visits)
    assert all(
        (obs["flags"] == 0) & (obs.err > 0) & (obs.err <= 0.10) & (obs.mag > 12.5) & (obs.mag < 21)
    )
    flux = 10 ** (-0.4 * (obs.mag - obs["median"]))
    obs["loss"] = 1 - flux
    obs["noise"] = np.maximum(0.01, np.maximum(obs.sigma, np.log(10) / 2.5 * flux * obs.err))
    return obs.sort_values(["campaign", "epic", "bkjd"])


if __name__ == "__main__":
    match()
    d = data()
    print(
        d.groupby("campaign").agg(
            stars=("epic", "nunique"),
            visits=("pid", "size"),
            exposures=("expid", "nunique"),
            sigma=("noise", "median"),
        )
    )
