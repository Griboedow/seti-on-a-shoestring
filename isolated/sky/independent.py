"""Offline replay of the four long TESS windows, including the January extension.

The default uses hours.npz and the original short-window frames.npz files.
With --zips it also checks the selection against the complete TESScut ZIPs
in sky/scratch (sectors 2, 19, 7) and january/scratch (sector 20). Names
are s{sector}_{source_id}.zip. Neither mode downloads or writes anything.
"""

import argparse
import io
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.interpolate import CubicSpline
from scipy.linalg import solve

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent
JAN = ROOT.parent / "january"
# Stored cube order, Gaia source and transit, TESS sector, original exposure row.
CASES = (
    (5481831003731432704, 98798059877048462, 2, 1223),
    (2251955536316460160, 123009248260165715, 19, 135),
    (5480059965377428096, 105765512308651025, 7, 659),
    (2258964167029150208, 124796498678687253, 20, 418),
)
SHIFTS = range(-24, 25, 2)


def close(a, b, tol=2e-6):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0, equal_nan=True)


def mad(x):
    return np.median(np.abs(x - np.median(x))) * 1.4826


def prediction(folder, sid, transit, sector, position):
    ranked = pd.read_csv(folder / "ranked.csv")
    row = ranked[(ranked.source_id == sid) & (ranked.transit_id == transit)]
    assert len(row) == 1
    r = next(row.itertuples())
    assert r.sector == sector
    detector = pd.read_csv(folder / "detector.csv")
    det = detector[(detector.source_id == sid) & (detector.transit_id == transit)]
    assert len(det) == 1 and det.floor.iloc[0] > 0
    if hasattr(r, "base"):
        close(1 - r.g_flux / r.base, r.g_loss)

    # Invert the projected light time with a cubic spline through JPL positions.
    # This alternative interpolation does not use the published orbit routine.
    gt = Time(2455197.5, r.g_obs_time, format="jd", scale="tcb").tdb
    close(gt.jd - 2457000, r.bjd, 1e-8)
    coord = SkyCoord(r.ra, r.dec, unit="deg").directional_offset_by(
        np.arctan2(r.pmra, r.pmdec) * u.rad,
        (gt.jyear - r.ref_epoch) * np.hypot(r.pmra, r.pmdec) * u.mas,
    )
    assert coord.separation(SkyCoord(r.ra_now, r.dec_now, unit="deg")).arcsec < 0.001
    ray = coord.cartesian.xyz.value
    bjd = gt.jd1 - 2457000 + gt.jd2
    clock = bjd
    for _ in range(5):
        clock = bjd - np.dot(position(clock), ray) / c.to_value(u.au / u.day)
    close(clock * 86400, r.tdb * 86400, 0.01)

    mag = r.phot_g_mean_mag + np.polyval([-0.00522555, 0.0891337, -0.633923, 0.0324473], r.bp_rp)
    rate = r.g_loss * 10 ** (0.4 * (20.44 - mag))
    return r, coord, clock, rate


@dataclass
class Movie:
    index: np.ndarray
    time: np.ndarray
    quality: np.ndarray
    flux: np.ndarray
    err: np.ndarray
    x: float
    y: float


def archive_zip(folder, r, coord):
    path = folder / "scratch" / f"s{r.sector}_{r.source_id}.zip"
    with zipfile.ZipFile(path) as zi:
        for name in zi.namelist():
            if not name.lower().endswith(".fits"):
                continue
            with fits.open(io.BytesIO(zi.read(name)), memmap=False) as t:
                hdr = t[0].header
                chip = hdr["SECTOR"], hdr["CAMERA"], hdr["CCD"]
                if chip != (r.sector, r.camera, r.ccd):
                    continue
                close([hdr["RA_OBJ"], hdr["DEC_OBJ"]], [r.ra_now, r.dec_now], 1e-7)
                w = t[1].header
                assert w["TIMESYS"] == "TDB" and w["TIMEREF"] == "SOLARSYSTEM"
                assert w["TUNIT2"] == "d" and w["TUNIT5"] == w["TUNIT6"] == "e-/s"
                assert w["BJDREFI"] + w["BJDREFF"] == 2457000
                close([w["TIMEDEL"] * 86400, w["TIMEPIXR"]], [1800, 0.5], 0.001)
                x, y = WCS(t[2].header).world_to_pixel(coord)
                a = t[1].data
                return Movie(
                    np.arange(len(a)),
                    a["TIME"].astype(float) - a["TIMECORR"].astype(float),
                    a["QUALITY"].astype(int),
                    a["FLUX"].astype(float),
                    a["FLUX_ERR"].astype(float),
                    float(x),
                    float(y),
                )
    raise ValueError(f"No matching image detector in {path}")


def movie(i, folder, r, coord, clock, store, use_zips):
    m = Movie(
        store[f"{i}_index"],
        store[f"{i}_t"],
        store[f"{i}_quality"],
        store[f"{i}_flux"].astype(float),
        store[f"{i}_err"].astype(float),
        float(store[f"{i}_x"]),
        float(store[f"{i}_y"]),
    )
    assert np.all(np.diff(m.index) > 0) and np.all(np.diff(m.time) > 0)
    # Tie the sparse archive back to the original 13-frame on-time cutout.
    a = pd.read_csv(folder / "attempts.csv")
    rows = a[(a.source_id == r.source_id) & (a.transit_id == r.transit_id) & (a["shift"] == 0)]
    assert len(rows) == 1
    cube = int(rows.cube.iloc[0])
    assert cube >= 0
    with np.load(folder / "frames.npz", allow_pickle=False) as short:
        old = short["index"][cube]
        assert old[6] == CASES[i][3]
        close([m.x, m.y], [short["x"][cube, 6], short["y"][cube, 6]])
        _, keep, little = np.intersect1d(m.index, old, return_indices=True)
        assert 6 in little
        for key in ("time", "quality", "flux", "err"):
            close(getattr(m, key)[keep], short[key][cube, little], 0)
    if not use_zips:
        return m
    full = archive_zip(folder, r, coord)
    close([m.x, m.y], [full.x, full.y], 2e-5)
    required = np.zeros(len(full.time), dtype=bool)
    for shift in SHIFTS:
        lag = abs(full.time - clock - shift) * 24
        required |= (lag <= 20) & ((lag >= 10) | (lag <= 1) | (shift == 0))
    np.testing.assert_array_equal(np.flatnonzero(required), m.index)
    for key in ("time", "quality", "flux", "err"):
        close(getattr(m, key), getattr(full, key)[m.index], 0)
    return full


def subtract(f, e, template, model, region):
    """Weighted normal equations with a fresh clipping mask on each pass."""
    diff = f - template
    use = region.copy()
    for iteration in range(3):
        assert use.sum() >= 50
        b = model[use]
        a = b.T / e[use] ** 2
        normal = a @ b
        coef = solve(normal, a @ diff[use], assume_a="pos")
        resid = diff - np.einsum("ijk,k->ij", model, coef)
        if iteration < 2:
            z = np.divide(resid, e, out=np.zeros_like(resid), where=region)
            use = region & (abs(z - np.median(z[use])) <= 4 * max(mad(z[use]), 1))
    return resid, np.linalg.inv(normal)


def statistics(before, after, out, fit, model, err, mask):
    sides = [np.array([fit[j][0][mask].sum() for j in side]) for side in (before, after)]
    means = [np.median(side) for side in sides]
    current = out[0][mask].sum()
    v = model[mask].sum(axis=0)
    formal = np.sqrt(np.sum(err[mask] ** 2) + v @ out[1] @ v)
    scatter = mad(np.concatenate([side - center for side, center in zip(sides, means)]))
    noise = max(scatter, formal) * np.sqrt(1 + np.pi / (2 * min(len(before), len(after))))
    return (min(means) - current) / noise, np.mean(means) - current, noise


def verify_model(
    m,
    before,
    after,
    center,
    valid,
    model,
    template,
    area,
    xy,
    check,
    signal,
    prefix,
    profile,
    neighbors,
):
    core = abs(xy) <= 2
    flanks = np.r_[before, after]

    def reduce_row(j):
        return subtract(m.flux[j], m.err[j], template, model, area & valid[j])

    fits_by_row = {j: reduce_row(j) for j in np.r_[flanks, [center]]}

    def measure(j, aperture=core, injected=None):
        out = injected if injected is not None else fits_by_row.get(j)
        if out is None:
            out = reduce_row(j)
        return statistics(before, after, out, fits_by_row, model, m.err[j], aperture)

    def verify_scores(j, expected):
        close(measure(j), [expected[prefix + k] for k in ("score", "loss", "noise")])

    verify_scores(center, check)
    for seconds in (30, 40, 300, 1800):
        fake = m.flux[center] - signal * (seconds / 1800)
        injected = subtract(fake, m.err[center], template, model, area)
        close(measure(center, injected=injected)[0], check[prefix + f"score{seconds}"])
    if not prefix:
        diff = np.median([fits_by_row[j][0] for j in flanks], axis=0) - fits_by_row[center][0]
        inner = abs(xy) <= 2.4
        weights = np.maximum(0, diff[inner])
        offset = abs(np.dot(xy[inner], weights)) / weights.sum() if weights.sum() else np.nan
        close(offset, check["offset"])
        remote = []
        for theta in np.linspace(0, 2 * np.pi, 8, endpoint=False):
            ap = np.abs(xy - 7 * np.exp(1j * theta)) <= 2
            if np.isfinite(model[ap]).all() and valid[center][ap].all():
                remote.append(measure(center, aperture=ap)[0])
        assert len(remote) == check["field_n"]
        assert np.sum(np.array(remote) >= 5) == check["field_hits"]
        close(max(remote), check["field_max"])
    for j, entry in profile.items():
        verify_scores(j, entry)
    return [measure(j)[0] for j in neighbors]


def check_window(m, valid, xy, signal, clock, shift, check, profile):
    lag = (m.time - clock - shift) * 24
    center = np.nanargmin(abs(lag))
    status = check["status"]
    if abs(lag[center]) > 0.25:
        assert status == "no frame"
        return
    if m.quality[center]:
        assert status == "quality"
        return
    clean = valid[:, abs(xy) <= 3].all(axis=1) & (m.quality == 0)
    if not clean[center]:
        assert status == "bad pixels"
        return
    before = np.flatnonzero(clean & (lag <= -10) & (lag >= -20))
    after = np.flatnonzero(clean & (lag <= 20) & (lag >= 10))
    assert (check["before"], check["after"], check["index"]) == (
        len(before),
        len(after),
        m.index[center],
    )
    if min(len(before), len(after)) < 8:
        assert status == "short baseline"
        if not shift:
            assert profile.empty
        return
    assert status == "usable"
    profiles = {}
    if not shift:
        good = np.flatnonzero(clean & (abs(lag) <= 20))
        np.testing.assert_array_equal(profile["index"], m.index[good])
        assert profile.loc[profile.center, "index"].tolist() == [m.index[center]]
        close(profile.hours.values, lag[good], tol=1e-6)
        profiles = dict(zip(good, profile.to_dict("records")))
    template = np.median(m.flux[np.r_[before, after]], axis=0)
    gy, gx = np.gradient(template)
    matrix = np.stack(
        [np.ones_like(gx), xy.real, xy.imag, template - np.nanmedian(template), gx, gy], axis=-1
    )
    area = (abs(xy) > 3) & (abs(xy) < 9.5) & valid[center] & np.isfinite(matrix).all(axis=2)
    assert area.sum() >= 100
    neighbors = np.flatnonzero(
        clean & (abs(m.index - m.index[center]) == 1) & (abs(m.time - m.time[center]) * 1440 <= 35)
    )
    scores = [
        verify_model(
            m,
            before,
            after,
            center,
            valid,
            model,
            template,
            area,
            xy,
            check,
            signal,
            name,
            profiles,
            neighbors,
        )
        for name, model in [("", matrix), ("sky_", matrix[:, :, :3])]
    ]
    adjacent = max((min(pair) for pair in zip(*scores)), default=np.nan)
    close(adjacent, check["adjacent"])
    close(signal[abs(xy) <= 2].sum(), check["expected"])
    close(check["loss"] / check["expected"], check["ratio"])
    for k in ("", "40", "300", "1800"):
        assert check["pass" + k] == (min(check["score" + k], check["sky_score" + k]) >= 5)
    assert check["depth_pass"] == (0.5 <= check["ratio"] <= 2)
    assert check["image_pass"] == (
        check["pass"]
        and check["offset"] <= 1
        and check["field_hits"] < 2
        and check["field_n"] >= 7
        and adjacent >= 3
    )


def run(use_zips):
    results = pd.read_csv(ROOT / "hours.csv")
    profiles = pd.read_csv(ROOT / "profiles.csv")
    assert len(results) == 100 and not results.duplicated(["source_id", "shift"]).any()
    assert len(profiles) == 239 and not profiles.duplicated(["source_id", "index"]).any()
    assert set(profiles.source_id) == {case[0] for case in CASES[1:]}
    with np.load(ROOT.parents[1] / "footprints" / "trajectory.npz", allow_pickle=False) as orbit:
        state = orbit["state"]
    position = CubicSpline(state[:, 0], state[:, 1:4], axis=0, extrapolate=False)
    with np.load(ROOT / "hours.npz", allow_pickle=False) as store:
        for i, (sid, transit, sector, expected_index) in enumerate(CASES):
            folder = JAN if sector == 20 else ROOT
            r, coord, clock, rate = prediction(folder, sid, transit, sector, position)
            m = movie(i, folder, r, coord, clock, store, use_zips)
            y, x = np.indices((21, 21))
            xy = x - m.x + 1j * (y - m.y)
            valid = np.isfinite(m.flux) & np.isfinite(m.err) & (m.err > 0)
            m.flux[~valid] = np.nan
            weights = np.exp(-(abs(xy) ** 2) / (2 * 0.9**2))
            signal = weights * (rate / weights.sum())
            on = results[results.source_id == sid].set_index("shift")
            assert set(on.index) == set(SHIFTS)
            profile = profiles[profiles.source_id == sid]
            for shift in SHIFTS:
                check_window(m, valid, xy, signal, clock, shift, on.loc[shift].to_dict(), profile)
            central = np.nanargmin(abs(m.time - clock))
            assert m.index[central] == expected_index and m.quality[central] == 0
            offset = (m.time[central] - clock) * 86400
            controls = on[(on.index != 0) & (on.status == "usable")]
            assert len(controls) >= 5 and not controls.image_pass.any()
            if i == 0:
                assert on.loc[0, "status"] == "short baseline"
            else:
                assert on.loc[0, "image_pass"] and on.loc[0, "depth_pass"]
            print(
                f"{sid} sector {sector} row {expected_index} offset {offset:+.2f} s, "
                f"{on.loc[0, 'status']}, {len(profile)} profile samples, {len(controls)} usable controls"
            )
    print("All 100 windows and 239 profile samples checked. Three on-time matches.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--zips", action="store_true", help="Recompute from the original cached FITS files"
    )
    run(parser.parse_args().zips)
