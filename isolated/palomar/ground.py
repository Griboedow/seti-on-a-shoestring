"""One quadrant in memory. Join DR24 catalog epochs to actual exposure IDs."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from fetch import parquet
from inventory import ROOT, SCR, xyz
from scipy.spatial import cKDTree

iers.conf.auto_download = False
PALOMAR = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
RAD = np.pi / 648000
SCALE = np.log(10.0) / 2.5
COLS = [
    "objectid",
    "filterid",
    "fieldid",
    "rcid",
    "objra",
    "objdec",
    "nepochs",
    "hmjd",
    "mag",
    "magerr",
    "catflags",
]


def event_grid(events, unit):
    # The Parquet times are heliocentric MJD at the exposure midpoint.
    # Earth center is sufficient for a 2 second association tolerance.
    times = Time(events.obsjd.values + 15 / 86400, format="jd", scale="utc")
    earth = get_body_barycentric("earth", times)
    sun = get_body_barycentric("sun", times)
    delay = (earth - sun).xyz.to_value("au") * (499.00478384 / 86400)
    return times.mjd + unit @ delay


def btjd(times, ra, dec):
    mid = Time(times + 15 / 86400, format="jd", scale="utc", location=PALOMAR)
    pos = SkyCoord(ra, dec, unit="deg")
    return (mid.tdb + mid.light_travel_time(pos)).jd - 2457000


def mad(z):
    return 1.4826 * np.median(abs(z - np.median(z)))


def baseline(path, r):
    # Extract the repeated clean references first. Only the small bright
    # subset needs an error model and comparison at individual exposures.
    count = {
        "objects": 0,
        "ten_clean": 0,
        "hundred": 0,
        "bright": 0,
        "stable": 0,
        "quiet": 0,
        "isolated": 0,
    }
    pos, stars, data = [], [], []
    file = pq.ParquetFile(path)
    for batch in file.iter_batches(batch_size=1024, columns=COLS, use_threads=False):
        assert np.all(batch["fieldid"].to_numpy() == r.field)
        assert np.all(batch["rcid"].to_numpy() == r.rcid)
        assert np.all(batch["filterid"].to_numpy() == 1)
        count["objects"] += batch.num_rows
        sizes = batch["nepochs"].to_numpy()
        arrays = [batch[k].flatten().to_numpy() for k in ("hmjd", "mag", "magerr", "catflags")]
        values = [batch[k].to_numpy() for k in ("objectid", "objra", "objdec")]
        starts = np.r_[0, sizes.cumsum()]
        assert all(len(a) == starts[-1] for a in arrays)
        for i in np.flatnonzero(sizes >= 10):
            oid, x, y = (a[i] for a in values)
            sl = slice(starts[i], starts[i + 1])
            t, m, e, b = (a[sl] for a in arrays)
            clean = (b == 0) & np.isfinite(m) & (e > 0) & (e <= 0.06)
            n = int(clean.sum())
            if n < 10:
                continue
            count["ten_clean"] += 1
            g = m[clean].astype(float)
            g0 = np.median(g)
            pos.append((x, y, g0))
            if n < 100:
                continue
            count["hundred"] += 1
            if not 13.5 <= g0 <= 16.75:
                continue
            count["bright"] += 1
            flux = 10.0 ** (-0.4 * (g - g0))
            scatter = mad(flux)
            if scatter > 0.025 or np.quantile(abs(flux - 1), 0.95) > 0.06:
                continue
            count["stable"] += 1
            err = np.hypot(scatter, SCALE * flux * e[clean])
            if np.any((flux <= 0.90) & (1 - flux >= 5 * err)):
                continue
            stars.append(
                {
                    "oid": int(oid),
                    "ra": float(x),
                    "dec": float(y),
                    "mag": g0,
                    "scatter": scatter,
                    "n_clean": n,
                    "n_all": len(t),
                    "source": len(pos) - 1,
                }
            )
            ix = np.argsort(t)
            data.append((t[ix], m[ix], e[ix], b[ix]))
    assert len(stars) > 0
    s = pd.DataFrame(stars)
    ref = np.asarray(pos)
    tree = cKDTree(xyz(ref[:, 0], ref[:, 1]))
    checks = tree.query_ball_point(xyz(s.ra, s.dec), 2 * np.sin(15 * RAD))
    s["iso"] = [
        not any(j != q.source and ref[j, 2] <= q.mag + 2.5 for j in js)
        for q, js in zip(s.itertuples(), checks)
    ]
    count.update(quiet=len(s), isolated=int(s.iso.sum()))
    return s.drop(columns=["source"]), data, count


def associate(events, s, data):
    # Dense arrays are short, with one column per predicted observation.
    pred = event_grid(events, xyz(s.ra, s.dec))
    delta, flags, flux, magerr = [np.full(pred.shape, np.nan) for _ in range(4)]
    for i, (t, m, e, b) in enumerate(data):
        j = np.searchsorted(t, pred[i])
        k = np.maximum(0, j - 1)
        j = np.minimum(j, len(t) - 1)
        j = np.where(abs(t[k] - pred[i]) < abs(t[j] - pred[i]), k, j)
        delta[i] = (t[j] - pred[i]) * 86400
        flags[i] = b[j]
        flux[i] = 10.0 ** (-0.4 * (m[j].astype(float) - s.mag.iloc[i]))
        magerr[i] = e[j]
    matched = abs(delta) <= 2.0
    veto = matched & (flags == 32768)
    ok = veto & (magerr > 0) & (magerr <= 0.06) & np.isfinite(flux)
    target = s.iso.to_numpy()[:, None]
    pools = {
        "missing": ~matched,
        "unflagged": matched & (flags == 0),
        "other": matched & (flags != 0) & ~veto,
        "poor_error": veto & ~ok,
        "eligible": ok,
    }
    counts = pd.DataFrame({key: (arr & target).sum(axis=0) for key, arr in pools.items()})
    counts["all_quiet_matches"] = matched.sum(axis=0)
    counts["max_delta"] = np.max(np.where(matched, abs(delta), 0.0), axis=0)
    assert (counts[list(pools)].sum(axis=1) == target.sum()).all()
    # Persist rounded relative flux and error as measured inputs.
    return counts, ok, flux.astype("f4"), magerr.astype("f4")


def cut_path(i):
    return SCR / f"p{i}.npz"


def reduce(r, events):
    dest = cut_path(r.Index)
    if dest.exists():
        return
    path = parquet(r)
    s, data, stat = baseline(path, r)
    coverage, valid, f, e = associate(events, s, data)
    coverage["expid"] = events.expid.values
    i, j = np.nonzero(valid)
    np.savez_compressed(
        dest,
        star=s.to_records(index=False),
        counts=coverage.to_records(index=False),
        census=pd.DataFrame([stat]).to_records(index=False),
        i=i.astype("u2"),
        j=j.astype("u2"),
        flux=f[i, j],
        error=e[i, j],
    )
    with np.load(dest) as a:
        assert len(a["i"]) == len(i) and len(a["star"]) == len(s) < 65536
    print(
        "Reduced",
        r.Index,
        stat,
        "exposures",
        len(events),
        "eligible",
        coverage.eligible.sum(),
        "matches",
        len(i),
        "cache bytes",
        dest.stat().st_size,
        flush=True,
    )
    path.unlink()


def windows(r, z):
    return z[(z.field == r.field) & (z.rcid == r.rcid)].sort_values("expid").reset_index(drop=True)


def main():
    queue = pd.read_csv(ROOT / "queue.csv")
    z = pd.read_csv(ROOT / "crossings.csv")
    rows = (r for r in queue.itertuples() if not cut_path(r.Index).exists())
    # Overlap two network transfers with a single-threaded reduction.
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = []
        while True:
            while len(pending) < 3 and (r := next(rows, None)) is not None:
                pending.append((r, pool.submit(parquet, r)))
            if not pending:
                return
            r, future = pending.pop(0)
            future.result()
            reduce(r, windows(r, z))


if __name__ == "__main__":
    main()
