"""Offline interval comparison. --check compares all outputs to the saved CSVs."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent
HD = SkyCoord(234.276, -19.143, unit="deg")
MARGIN = 15 / 1440  # days
EXPOSURE = 7.7 / 86400
OFFSET = 2454833.0 - 2400000.5


def bary(mjd):
    """Geocentric MJD(UTC) to BJD(TDB) minus 2,400,000.5."""
    t = Time(mjd, format="mjd", scale="utc")
    earth = get_body_barycentric("earth", t, ephemeris="builtin")
    return t.tdb.mjd + (earth.dot(HD.cartesian) / c).to_value(u.day)


def geocentric(bmjd):
    x = bmjd.copy()
    for _ in range(4):
        x += bmjd - bary(x)
    np.testing.assert_allclose(bary(x), bmjd, atol=1e-9, rtol=0)
    return x


def gap(a, b, x, y):
    """Pairwise signed gaps in days. Touching and overlapping intervals have gap <= 0."""
    return np.maximum(a[:, None] - y, x - b[:, None])


def compare():
    k = pd.read_csv(ROOT / "../../smear/events.csv")
    scans = pd.read_csv(ROOT / "../../floor/target.csv", usecols=["scan_id", "mjd"])
    q = pd.read_csv(ROOT / "queries.csv")
    p = pd.read_csv(ROOT / "pointings.csv", dtype={"extra": str})
    n = pd.read_csv(ROOT / "neowise.csv")
    assert len(n) == q.set_index("key").loc["HD_neowise", "rows"]
    assert n.groupby(["scan_id", "frame_num"]).mjd.nunique().max() == 1
    frames = n.drop_duplicates(["scan_id", "frame_num"]).sort_values("mjd")
    half = k.duration_hours.to_numpy() / 48
    start, stop = k.bkjd.to_numpy() + OFFSET - half, k.bkjd.to_numpy() + OFFSET + half
    mids = bary(frames.mjd.to_numpy())
    distances = gap(start, stop, mids - EXPOSURE / 2, mids + EXPOSURE / 2)
    near = distances.argmin(axis=1)
    closest = frames.iloc[near]
    dips = pd.DataFrame(dict(event=k.event, start_bmjd=start, stop_bmjd=stop,
                             start_geo_mjd_utc=geocentric(start), stop_geo_mjd_utc=geocentric(stop),
                             nearest_scan=closest.scan_id.values, frame=closest.frame_num.values,
                             frame_mjd_utc=closest.mjd.values, frame_bmjd=mids[near],
                             gap_d=distances.min(axis=1), hits=(distances <= 0).sum(axis=1),
                             hits_15min=(distances <= MARGIN).sum(axis=1)))
    print(len(n), "records,", len(frames), "frames,", k.duration_hours.sum(), "hours in dips")
    print(dips.iloc[[0, -1]].to_string(index=False))
    images = pd.read_csv(ROOT / "images.csv")
    # The frozen query contains no images at all. Revisit footprints if this changes.
    assert images.empty and q.set_index("key").loc["HD_images", "rows"] == 0
    assert 57990 + 1 < dips.start_geo_mjd_utc.min() < dips.stop_geo_mjd_utc.max() < 58080 - 1
    assert 55268 + 1 < scans.mjd.min() < scans.mjd.max() < 60372 - 1

    table = []
    for query in q.itertuples():
        if query.key in ("HD_neowise", "HD_images"):
            continue
        r = p[p.key == query.key]
        assert len(r) == query.rows and (r.end > r.start).all()
        if query.key.startswith("HD_"):
            a, b = dips.start_geo_mjd_utc.to_numpy(), dips.stop_geo_mjd_utc.to_numpy()
            ids = k.event.to_numpy()
        else:
            a = b = scans.mjd.to_numpy()
            ids = scans.scan_id.to_numpy()
        d = gap(a, b, r.start.to_numpy(), r.end.to_numpy())
        row = dict(key=query.key, radius_deg=query.radius_deg, records=len(r), targets=len(a),
                   pairs=d.size, hits=int((d <= 0).sum()), hits_15min=int((d <= MARGIN).sum()))
        if len(r):
            i, j = np.unravel_index(d.argmin(), d.shape)
            row.update(closest_id=ids[i], target_mjd_utc=a[i], nearest_start=r.start.iloc[j],
                       nearest_end=r.end.iloc[j], gap_d=d[i, j])
        table.append(row)
    summary = pd.DataFrame(table)
    print(summary.to_string(index=False))
    return dict(intervals=dips, comparison=summary)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, result in compare().items():
        path = ROOT / (name + ".csv")
        if args.check:
            pd.testing.assert_frame_equal(pd.read_csv(path), result, rtol=0, atol=1e-9)
        else:
            result.to_csv(path, index=False, float_format="%.10f")
