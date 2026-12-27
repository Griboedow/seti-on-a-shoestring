"""Offline cross-check of the locked ZTF predictions and held-out TESS photometry.

By default, use the public reduced tables and stamps. Add --zips for all 22
MAST TESScut ZIPs in scratch/{tic}_{sector}.zip, or --ztf for the original
two IRSA cone responses in ../ground/scratch/{tic}.csv. No pipeline imports,
network requests, new period search or refitting of the hand-picked offsets.
Raw mode requires the exact archived responses. The extra plane fit is a
sensitivity check on individual fixed-window scores, not another selection.
"""

import argparse
import hashlib
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
GROUND = HERE.parent / "ground"
SOURCE = {256299188: 2258964167029150208, 229944268: 2251955536316460160}
FROZEN = "1cb0a7eab231cb83ef2487afa2bba6e24d0e2a72038ee6e6ea1558b172d54bbb"  # fe881c8
SECONDS_PER_AU = 499.004783836
SECTORS = {40, 41, *range(47, 56)}
APERTURES = {"large": 2, "small": 1.5}
iers.conf.auto_download = False


def same(x, y, tol=1e-8):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def ground(p, source, check_raw):
    primary = pd.read_csv(GROUND / f"forecast_{p.tic}.csv").iloc[0]
    assert primary["rank"] == 1 and primary.tic == p.tic
    same(primary.period, p.period, 1e-12)
    same(primary.epoch + p.offset_hours / 24, p.epoch, 1e-9)
    same(p.offset_hours / (24 * p.period) % 1, p.phase, 1e-12)
    req = pd.read_csv(GROUND / "requests.csv").set_index("tic").loc[p.tic]
    same([req.ra, req.dec], [source.ra.deg, source.dec.deg])
    z = pd.read_csv(GROUND / f"ztf_{p.tic}.csv.gz")
    assert set(z.tic) == {p.tic}
    if check_raw:
        path = GROUND / f"scratch/{p.tic}.csv"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == req.sha256
        original = pd.read_csv(path)
        keys = ["oid", "expid"]
        raw = original[original.filtercode.isin(["zg", "zr"])].set_index(keys).sort_index()
        reduced = z.set_index(keys).sort_index()
        assert raw.index.is_unique and raw.index.equals(reduced.index)
        cols = ["mjd", "hjd", "exptime", "mag", "magerr", "catflags", "ra", "dec"]
        same(raw[cols], reduced[cols], 1e-9)
        assert np.all(raw.filtercode == "z" + reduced.band)

    # Rebuild Palomar's barycentric position explicitly. IRSA HJD is a separate
    # check that MJD was shifted from shutter opening to exposure midpoint.
    site = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    t = Time(z.mjd, z.exptime / 172800, format="mjd", scale="utc", location=site)
    obs = get_body_barycentric("earth", t.tdb) + site.get_gcrs_posvel(t)[0]
    ray = source.cartesian.xyz.value * SECONDS_PER_AU
    bary = obs.xyz.to_value("au").T @ ray
    helio = bary - get_body_barycentric("sun", t.tdb).xyz.to_value("au").T @ ray
    same((z.hjd - t.utc.jd) * 86400, helio, 0.01)
    same((z.bjd - t.tdb.jd) * 86400, bary, 0.001)
    # Derive secondary cycles from the primary clock plus the rounded offset.
    cycles = ((t.tdb.jd - primary.epoch) + bary / 86400 - p.offset_hours / 24) / primary.period
    delta = (cycles - np.rint(cycles)) * primary.period
    sep = SkyCoord(z.ra.to_numpy(), z.dec.to_numpy(), unit="deg").separation(source).arcsec
    use = (
        (sep <= 1.5)
        & (z.catflags == 0)
        & (z.mag > 12.5)
        & (z.mag < 21)
        & (z.magerr > 0)
        & (z.magerr <= 0.1)
    )
    assert z[use].expid.is_unique and z[use].groupby("oid").size().min() >= 30
    np.testing.assert_array_equal(use, z.state == "used")
    points = pd.read_csv(GROUND / "eclipse_points.csv")
    sec = points[(points.tic == p.tic) & (points.event == "secondary")].set_index("expid")
    idx = use & (np.abs(delta) <= p.duration / 2)
    assert set(sec.index) == set(z.loc[idx, "expid"]) and len(sec) == idx.sum()
    same(delta[idx] * 24, sec.loc[z.loc[idx, "expid"], "hours"], 1e-6)
    base = z.loc[use].groupby("oid").mag.median()
    loss = 1 - 10 ** ((z.loc[idx, "oid"].map(base) - z.loc[idx, "mag"]) / 2.5)
    same(loss, sec.loc[z.loc[idx, "expid"], "loss"])
    print(
        f"TIC {p.tic}: {len(z)} ZTF times, phase {p.phase:.6f}, "
        f"{len(sec)} secondary points, median loss {loss.median():.3%}"
    )
    return primary.epoch - 2457000


def replay(row, data, stamps, xy, trajectory):
    path = HERE / f"scratch/{row.tic}_{row.sector}.zip"
    with zipfile.ZipFile(path) as archive:
        raw = archive.read(row.product)
    assert hashlib.sha256(raw).hexdigest() == row.sha256
    with fits.open(io.BytesIO(raw)) as hd:
        head = hd[0].header
        assert (head["SECTOR"], head["CAMERA"], head["CCD"]) == (row.sector, row.camera, row.ccd)
        same([head["RA_OBJ"], head["DEC_OBJ"]], [row.ra, row.dec])
        h = hd[1].header
        assert h["TIMESYS"] == "TDB" and h["TIMEREF"] == "SOLARSYSTEM" and h["TIMEPIXR"] == 0.5
        assert h["BJDREFI"] + h["BJDREFF"] == 2457000 and h["TUNIT2"] == "d"
        assert h["TUNIT5"] == h["TUNIT6"] == "e-/s"
        same(h["TIMEDEL"] * 86400, 600)
        x, y = WCS(hd[2].header).world_to_pixel(xy)
        same([x, y], [[row.x, row.other_x], [row.y, row.other_y]])
        d = hd[1].data
        assert len(d) == row.records
        detector_time = d["TIME"].astype(float) - d["TIMECORR"].astype(float)
        # Interpolate positions alone, independent of the Hermite velocity terms.
        light = trajectory(detector_time) @ xy[0].cartesian.xyz.value
        time = detector_time + light * SECONDS_PER_AU / 86400
        flux = d["FLUX"].astype(float)
        err = d["FLUX_ERR"].astype(float)
        valid = np.isfinite(flux) & np.isfinite(err) & (err > 0)
        yy, xx = np.indices((13, 13))
        r = np.hypot(xx - x[0], yy - y[0])
        ring = (r > 3) & (r <= 5.9)
        keep = (d["QUALITY"] == 0) & np.isfinite(time)
        keep &= valid[:, r <= 2].all(1) & (valid[:, ring].sum(1) >= 46)
    np.testing.assert_array_equal(np.where(keep)[0], data["index"])
    dt = (time[keep] - data.bjd.to_numpy()) * 86400
    same(dt, 0, 0.01)
    # Solve the plane as normal equations on flattened pixel coordinates.
    image = np.where(valid[keep], flux[keep], np.nan).reshape(keep.sum(), -1)
    image -= np.median(image, axis=0)
    var = err[keep].reshape(image.shape) ** 2
    sky = np.where(ring.ravel() & np.isfinite(image).all(axis=0))[0]
    assert len(sky) >= 42
    basis = np.column_stack((np.ones(r.size), xx.ravel() - x[0], yy.ravel() - y[0]))
    for _ in range(2):
        a = basis[sky]
        fit = np.linalg.solve(a.T @ a, a.T @ image[:, sky].T)
        residual = image - (basis @ fit).T
        mad = np.median(np.abs(residual[:, sky]), axis=0)
        sky = sky[mad <= 4 * max(np.median(mad), 1e-10)]
    assert len(sky) == row.sky
    same(fit[0], data.background)
    for name, radius in APERTURES.items():
        ap = r.ravel() <= radius
        same(residual[:, ap].sum(1), data[name])
        uncertainty = var[:, ap].sum(1) + np.median(var[:, sky], axis=1) * ap.sum() ** 2 / len(sky)
        same(np.sqrt(uncertainty), data[name + "_err"])
    subset = residual[data.pixel].reshape(stamps.shape).astype(np.float32)
    same(subset, stamps, 2e-6)
    # Sensitivity only. The reported plane comes from the second fit, while
    # the reported error floors use the sky selection after the second clip.
    # One extra fit brings the plane onto the same mask as those floors.
    fit3 = np.linalg.lstsq(basis[sky], image[:, sky].T, rcond=None)[0]
    extra = image - (basis @ fit3).T
    alt = pd.DataFrame(
        {name: extra[:, r.ravel() <= radius].sum(1) for name, radius in APERTURES.items()},
        index=data.index,
    )
    return np.max(np.abs(dt)), len(a) - len(sky), alt


def run(zips=False, ztf=False):
    locked = GROUND / "secondary.csv"
    assert hashlib.sha256(locked.read_bytes()).hexdigest() == FROZEN
    forecasts = pd.read_csv(locked)
    assert set(forecasts.tic) == set(SOURCE)
    key = ["tic", "sector"]
    files = pd.read_csv(HERE / "files.csv").merge(
        pd.read_csv(HERE / "sectors.csv"), on=key, how="outer", validate="1:1"
    )
    assert set(zip(files.tic, files.sector)) == {(i, s) for i in SOURCE for s in SECTORS}
    catalog = pd.read_csv(HERE.parent / "sky/tic.csv", dtype={"gaia": "string"})
    data = pd.read_csv(HERE / "flux.csv.gz")
    assert (
        set(data.tic) == set(SOURCE)
        and set(data.seconds) == {600}
        and len(data) == files.usable.sum()
    )
    if zips:
        with np.load(HERE.parents[1] / "footprints/trajectory.npz") as trajectory:
            state = trajectory["state"]
        spline = CubicSpline(state[:, 0], state[:, 1:4], extrapolate=False)
    timing = []
    with np.load(HERE / "pixels.npz") as pixels:
        assert set(pixels.files) == {f"{t}_{s}" for t in SOURCE for s in SECTORS}
        for p in forecasts.itertuples():
            field = files[files.tic == p.tic]
            assert set(field.source_id) == {SOURCE[p.tic]} and field.test.all()
            src = catalog[catalog.target == SOURCE[p.tic]].sort_values("arcsec")
            target, other = src.iloc[:2].itertuples()
            assert target.tic == p.tic and int(target.gaia) == SOURCE[p.tic]
            pos = field[["ra", "dec"]].drop_duplicates()
            assert len(pos) == 1
            ra, dec = pos.iloc[0]
            xy = SkyCoord([ra, other.ra], [dec, other.dec], unit="deg")
            primary = ground(p, xy[0], ztf)
            d = data[data.tic == p.tic]
            assert np.all(np.diff(d.bjd) > 0)
            alternate = []
            for row in field.itertuples():
                q = d[d.sector == row.sector]
                assert len(q) == row.usable and np.all(np.diff(q["index"]) > 0)
                c = (q.bjd - (p.epoch - 2457000)) / p.period
                take = np.abs(c - np.rint(c)) * p.period < 3 * p.duration + 0.001
                np.testing.assert_array_equal(take, q.pixel)
                stamp = pixels[f"{p.tic}_{row.sector}"]
                assert stamp.shape == (int(take.sum()), 13, 13)
                yy, xx = np.indices((13, 13))
                rad = np.hypot(xx - row.x, yy - row.y)
                for name, radius in APERTURES.items():
                    same(stamp[:, rad <= radius].astype(float).sum(axis=1), q.loc[take, name], 5e-5)
                if zips:
                    dt, clipped, alt = replay(row, q, stamp, xy, spline)
                    timing.append((dt, clipped))
                    alternate.append(alt)
            audit_events(p, primary, d, pd.concat(alternate) if zips else None)
    print(f"{len(data)} TESS rows, {data.pixel.sum()} selected stamps across {len(files)} products")
    if zips:
        delta, clipped = np.asarray(timing).T
        print(
            f"Raw replay: max time residual {delta.max():.6g} s, final plane pass removed "
            f"{int(clipped.sum())} additional pixels"
        )


def score(segments, floors):
    box, early, late = segments
    base = min(np.median(early), np.median(late))
    loss = base - np.median(box)
    levels = [1.4826 * np.median(np.abs(f - np.median(f))) for f in (early, late)]
    noise = max(*floors, *levels) * np.sqrt(
        (np.pi / 2) * (1 / len(box) + max(1 / len(early), 1 / len(late)))
    )
    return base, loss, noise, loss / noise


def audit_events(p, primary, d, alternate):
    # Assign every cadence to its nearest predicted cycle, then count actual
    # coverage. This includes partial coverage and missing sectors in the test.
    log = pd.read_csv(HERE / "events.csv")
    log = log[log.tic == p.tic].set_index(["kind", "cycle"])
    assert log.index.is_unique
    profile = pd.read_csv(HERE / "profiles.csv")
    profile = profile[profile.tic == p.tic]
    counted = set()
    hits = []
    t = d.bjd.to_numpy()
    clocks = {
        "primary": primary,
        "half": primary + p.period / 2,
        "secondary": primary + p.offset_hours / 24,
    }
    for kind, anchor in clocks.items():
        cycles = np.rint((t - anchor) / p.period).astype(int)
        for k in np.unique(cycles):
            expected = anchor + k * p.period
            lag = t - expected
            near = (cycles == k) & (np.abs(lag) <= 3 * p.duration)
            if np.unique(d.sector[near]).size != 1:
                continue
            inside = np.abs(lag) <= 0.5 * p.duration
            masks = [inside, near & (lag <= -1.5 * p.duration), near & (lag >= 1.5 * p.duration)]
            counts = np.array([m.sum() for m in masks])
            if np.any(counts < np.array([0.5, 0.75, 0.75]) * 144 * p.duration):
                continue
            row = log.loc[(kind, k)]
            counted.add((kind, k))
            same(counts, [row.n, row.before, row.after])
            same(row.bjd, expected, 1e-8)
            assert row.sector == d.sector[near].iloc[0]
            direct, blocked, alternative = [], [], []
            for aperture, prefix in [("large", ""), ("small", "small_")]:
                segments = [d.loc[m, aperture].to_numpy() for m in masks]
                err = d[aperture + "_err"]
                floors = [err[inside].median(), err[masks[1] | masks[2]].median()]
                metrics = score(segments, floors)
                same(metrics, [row[prefix + i] for i in ("base", "loss", "noise", "score")])
                direct.append(metrics[-1])
                hourly = []
                for segment, mask in zip(segments, masks):
                    group = pd.Series(segment).groupby(np.floor(24 * lag[mask]))
                    hourly.append(group.mean()[group.size() >= 3].to_numpy())
                if all(len(h) >= 2 for h in hourly):
                    blocked.append(score(hourly, [floors[0] / np.sqrt(6)])[-1])
                if kind == "secondary" and alternate is not None:
                    parts = [alternate.loc[d.index[m], aperture].to_numpy() for m in masks]
                    alternative.append(score(parts, floors)[-1])
            same(min(direct), row.weaker)
            same(min(blocked, default=np.nan), row.block_score)
            if kind == "secondary":
                use = np.abs(lag) <= p.duration
                tab = profile[profile.cycle == k]
                assert set(tab.sector) == {row.sector}
                same(lag[use] * 24, tab.dt, 1e-7)
                same(np.rint(lag[use] * 144), tab.bin)
                same(row.base - d.large[use], tab.loss)
                same(row.small_base - d.small[use], tab.small)
                hits.append(
                    [min(direct), min(blocked, default=np.nan), min(alternative, default=np.nan)]
                )
                if alternative and (min(direct) >= 5) != (min(alternative) >= 5):
                    print(
                        f"  Extra sky fit changes threshold result in S{int(row.sector)} "
                        f"cycle {k}: {min(direct):.3f} -> {min(alternative):.3f}"
                    )
    assert set(log.index) == counted
    assert set(profile.cycle) == {k for kind, k in counted if kind == "secondary"}
    report = np.sum(np.array(hits) >= 5, axis=0)
    print(
        f"TIC {p.tic}: {len(counted)} timed events, secondary scores >=5 for "
        f"{report[0]}/{len(hits)} direct, {report[1]}/{len(hits)} hourly"
        + (f", {report[2]}/{len(hits)} with the extra plane fit" if alternate is not None else "")
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--zips", action="store_true", help="Replay raw TESS ZIP files")
    cli.add_argument("--ztf", action="store_true", help="Match original ZTF cone rows")
    run(**vars(cli.parse_args()))
