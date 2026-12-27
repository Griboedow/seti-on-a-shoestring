"""One quadrant at a time, keeping calibrated, supported measurements."""

import hashlib
import re
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests
from acquire import PRIOR, ROOT, SCR, queue
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.spatial import cKDTree

RAD = np.pi / 648000
SCALE = np.log(10) / 2.5


def xyz(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def metadata(name, url):
    p = PRIOR / "scratch" / name
    if not p.exists():
        p = SCR / name
        if not p.exists():
            time.sleep(0.8)
            r = requests.get(url, timeout=95)
            r.raise_for_status()
            p.write_bytes(r.content)
    return p


def windows():
    path = ROOT / "sectors.csv"
    if path.exists():
        return pd.read_csv(path)
    q = queue()
    units = xyz(q.ra, q.dec)
    blocks = []
    for sector in [56, 57, 58, 59, 60, *range(73, 87)]:
        url = f"https://heasarc.gsfc.nasa.gov/docs/tess/sector{sector}_summary.html"
        report = metadata(f"sec{sector}", url).read_text()
        dates = re.findall(
            r"<td>\s*(\d{4}-\d{2}-\d{2})\s*-\s*(\d{4}-\d{2}-\d{2})\s*</td>", report
        )
        lo = Time(dates[0][0]).mjd
        hi = Time(dates[-1][-1]).mjd + 1
        if sector == 85:
            hi = Time("2024-11-22").mjd
        if sector == 86:
            hi = Time("2024-12-19").mjd
        url = f"https://tess.mit.edu/public/target_lists/2m/all_targets_S{sector:03d}_v1.csv"
        stars = pd.read_csv(metadata(f"S{sector}", url), comment="#")
        d, j = cKDTree(xyz(stars.RA, stars.Dec)).query(units)
        blocks.append(
            pd.DataFrame(
                {
                    "q": q.index,
                    "sector": sector,
                    "lo": lo,
                    "hi": hi,
                    "deg": 2 * np.rad2deg(np.arcsin(d / 2)),
                    "camera": stars.Camera.values[j],
                    "ccd": stars.CCD.values[j],
                }
            )
        )
    a = pd.concat(blocks, ignore_index=True)
    a.to_csv(path, index=False, float_format="%.10g")
    return a


def baseline(path, row):
    count = {
        "objects": 0,
        "ten_clean": 0,
        "hundred": 0,
        "bright": 0,
        "quiet": 0,
        "isolated": 0,
    }
    full = []
    stars = []
    events = []
    cols = [
        "objectid",
        "objra",
        "objdec",
        "fieldid",
        "rcid",
        "filterid",
        "nepochs",
        "hmjd",
        "mag",
        "magerr",
        "catflags",
    ]
    for batch in pq.ParquetFile(path).iter_batches(
        batch_size=1024, columns=cols, use_threads=False
    ):
        count["objects"] += batch.num_rows
        for key, v in [("fieldid", row.field), ("rcid", row.rcid), ("filterid", 2)]:
            assert np.all(batch[key].to_numpy() == v)
        oid, ra, dec, n = [
            batch[k].to_numpy() for k in ("objectid", "objra", "objdec", "nepochs")
        ]
        data = [
            batch[k].flatten().to_numpy() for k in ("hmjd", "mag", "magerr", "catflags")
        ]
        start = np.r_[0, n.cumsum()]
        assert all(start[-1] == len(v) for v in data)
        for i in np.flatnonzero(n >= 10):
            t, m, e, b = (v[start[i] : start[i + 1]] for v in data)
            keep = (b == 0) & np.isfinite(t) & np.isfinite(m) & (e > 0) & (e <= 0.06)
            nn = keep.sum()
            if nn < 10:
                continue
            ref = np.median(m[keep].astype(float))
            count["ten_clean"] += 1
            full.append((ra[i], dec[i], ref))
            if nn < 100:
                continue
            count["hundred"] += 1
            if not 13.5 <= ref <= 16.75:
                continue
            count["bright"] += 1
            ratio = 10 ** (-0.4 * (m[keep].astype(float) - ref))
            mad = 1.4826 * np.median(abs(ratio - np.median(ratio)))
            if mad > 0.04:
                continue
            stars.append(
                {
                    "oid": int(oid[i]),
                    "ra": float(ra[i]),
                    "dec": float(dec[i]),
                    "mag": ref,
                    "scatter": mad,
                    "n": int(nn),
                    "index": len(full) - 1,
                }
            )
            events.append((t[keep], ratio, e[keep]))
    s = pd.DataFrame(stars)
    ref = np.array(full)
    near = cKDTree(xyz(*ref[:, :2].T)).query_ball_point(xyz(s.ra, s.dec), 30 * RAD)
    s["iso"] = [
        not any(k != i and ref[k, 2] <= g + 2.5 for k in js)
        for js, i, g in zip(near, s["index"], s.mag)
    ]
    count.update(quiet=len(s), isolated=int(s.iso.sum()))
    return s.drop(columns="index"), events, count


def associate(s, events, areas):
    units = xyz(s.ra, s.dec)
    ids = np.repeat(np.arange(len(s)), s.n)
    t, f, e = (np.concatenate(d) for d in zip(*events))
    use = np.zeros(len(t), int)
    for a in areas.itertuples():
        use[(t >= a.lo) & (t < a.hi)] = a.sector
    idx = use > 0
    star, t, f, e, sector = (v[idx] for v in (ids, t, f, e, use))
    assert len(t)
    # Recover the common spacecraft-independent Earth exposure time to a few
    # seconds from HMJD. Interpolated daily projections suffice for grouping.
    grid = np.arange(int(t.min()) - 1, int(t.max()) + 3)
    dates = Time(grid, format="mjd", scale="utc")
    sun = get_body_barycentric("sun", dates)
    earth = get_body_barycentric("earth", dates)
    proj = (earth - sun).xyz.to_value("au") * (499.00478384 / 86400)
    delay = np.sum(
        units[star] * np.stack([np.interp(t, grid, y) for y in proj], axis=1), axis=1
    )
    utc = t - delay
    order = np.argsort(utc)
    slices = np.split(order, np.flatnonzero(np.diff(utc[order]) > 3 / 86400) + 1)
    neigh = np.full((len(star), 12), len(star), dtype="i4")
    for ix in slices:
        if len(ix) < 6:
            continue
        assert np.ptp(utc[ix]) < 3 / 86400
        assert len(np.unique(star[ix])) == len(ix)
        u = units[star[ix]]
        _dist, j = cKDTree(u).query(u, k=13, distance_upper_bound=360 * RAD)
        neigh[ix] = np.r_[ix, len(star)][j[:, 1:]]
    target = s.iso.values[star]
    star, t, f, e, sector, neigh = (a[target] for a in (star, t, f, e, sector, neigh))
    # Original reference flux array, retained separately from the isolated targets.
    refs = np.concatenate([d[1] for d in events])[idx]
    controls = np.r_[refs, np.nan][neigh]
    n = np.isfinite(controls).sum(axis=1)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        med = np.nanmedian(controls, axis=1)
        mad = 1.4826 * np.nanmedian(abs(controls - med[:, None]), axis=1)
    ok = (n >= 5) & (abs(med - 1) <= 0.04) & (mad <= 0.04)
    error = (
        np.sqrt(
            s.scatter.values[star] ** 2
            + (f * e * SCALE) ** 2
            + np.pi / 2 * mad**2 / n.clip(1)
        )
        / med
    )
    data = {
        "i": star[ok].astype("u2"),
        "hmjd": t[ok],
        "flux": (f / med)[ok].astype("f4"),
        "error": error[ok].astype("f4"),
        "nref": n[ok].astype("u1"),
        "median": med[ok].astype("f4"),
        "mad": mad[ok].astype("f4"),
        "sector": sector[ok].astype("u1"),
    }
    stats = {
        "in_sector": len(t),
        "enough": int((n >= 5).sum()),
        "supported": int(ok.sum()),
        "measured": len(np.unique(data["i"])),
        "exposures": len(slices),
    }
    return data, stats


def main():
    q = queue()
    sky = windows()
    pending = set(q.index)
    while pending:
        before = len(pending)
        for i in sorted(pending):
            row = q.loc[i]
            p = SCR / Path(row.file).name
            dest = SCR / f"p{i}.npz"
            if dest.exists() or (SCR / f"failed{i}").exists():
                pending.remove(i)
                continue
            if not p.exists():
                continue
            with p.open("rb") as f:
                assert hashlib.file_digest(f, "md5").hexdigest() == row.md5
            s, obs, census = baseline(p, row)
            data, stats = associate(s, obs, sky[(sky.q == i) & (sky.deg <= 0.75)])
            census.update(stats, q=i)
            np.savez_compressed(
                dest,
                star=s.to_records(index=False),
                census=pd.DataFrame([census]).to_records(index=False),
                **data,
            )
            print(i, census, flush=True)
            pending.remove(i)
            p.unlink()
        if len(pending) == before:
            if "--available" in sys.argv:
                return
            time.sleep(2.0)


if __name__ == "__main__":
    main()
