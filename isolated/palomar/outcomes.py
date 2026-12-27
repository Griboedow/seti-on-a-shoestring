"""Reconcile supported trials, timing and the Palomar–TESS projected baseline."""

import numpy as np
import pandas as pd
from astropy.constants import au, c
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from inventory import xyz
from movie import LIGHT_DAYS, ROOT, trajectory

iers.conf.auto_download = False


def geometry(n):
    site = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    utc = Time(n.obsjd.to_numpy(), 15.0 / 86400.0, scale="utc", format="jd", location=site)
    center = get_body_barycentric("earth", utc).xyz.to_value("au").T
    observatory = center + site.get_gcrs_posvel(utc)[0].xyz.to_value("au").T
    sightline = xyz(n.ra, n.dec)
    b = n.btjd.to_numpy()
    t = b.copy()
    for _ in range(4):
        t = b - LIGHT_DAYS * np.sum(trajectory()(t) * sightline, axis=1)
    shift = (trajectory()(t) - observatory) * au.to_value("km")
    separation = np.linalg.norm(np.cross(shift, sightline), axis=1)
    lag = (t - (utc.tdb.jd1 - 2457000 + utc.tdb.jd2)) * 86400
    assert np.max(abs(lag + np.sum(shift * sightline, axis=1) / c.to_value("km/s"))) < 0.001
    assert np.all((separation > 0) & (separation < 500000))
    return pd.DataFrame(
        {
            "rank": n["rank"],
            "primary": n.primary,
            "oid": n.oid,
            "utc": utc.isot,
            "projected_km": separation,
            "tess_lag_s": lag,
            "ground_loss": n.loss,
        }
    )


def status(clip, r):
    if r.ok:
        return "supported"
    if not r.bracket:
        return "bracket"
    if r.coverage < 0.95:
        return "overlap"
    if min(r.n1, r.n2) < 8:
        return "flanks"
    prefix = f"t{r.rank}_"
    t = (clip[prefix + "time"] - clip[prefix + "time"][19]) * 86400 + r.dt1
    mask = (
        clip[prefix + "in_data"]
        & (clip[prefix + "quality"] == 0)
        & np.isfinite(clip[prefix + "formal"])
    )
    net = clip[prefix + "net"]
    means = [np.nanmedian(net[mask & (s * t >= 600) & (s * t <= 3600)]) for s in (-1, 1)]
    if np.mean(means) <= 0:
        return "nonpositive baseline"
    return "noise estimate"


def outcomes():
    table = geometry(pd.read_csv(ROOT / "nominations.csv"))
    data = pd.read_csv(ROOT / "validation.csv")
    movies = pd.read_csv(ROOT / "movies.csv")
    table["status"] = movies.set_index("rank").source.reindex(table["rank"]).to_numpy()
    with np.load(ROOT / "clips.npz") as clips:
        for r in data.itertuples(index=False):
            table.loc[table["rank"] == r.rank, "status"] = status(clips, r)
    data["tess_loss"] = data.depth
    data["sigma"] = data.err / data.normal
    data["upper_rank"] = np.where(data.ok, data.above / data.supported_offsets, np.nan)
    key = ["rank", "tess_loss", "sigma", "score", "upper_rank", "comparison_ok", "confirmed"]
    table = table.merge(data[key], how="left", on="rank", validate="one_to_one")
    table.to_csv(ROOT / "outcomes.csv", index=False, float_format="%.10g")
    actual = table[table.primary]
    test = actual[actual.status == "supported"]
    print(actual.status.value_counts().to_dict())
    print("Projected km", actual.projected_km.min(), actual.projected_km.max())
    print("Strongest score", test.score.max(), "median precision", test.sigma.median())


if __name__ == "__main__":
    outcomes()
