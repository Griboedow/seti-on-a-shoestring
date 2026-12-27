"""Extract the three fixed TESScut windows, keeping time series and mean contrast images."""

import hashlib
import io
import zipfile

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from fetch import CASES, MAST, ROOT, filename, params
from scipy.interpolate import CubicHermiteSpline

iers.conf.auto_download = False
PERIOD = 63.35392571956558
EPOCH = 1507.059724
MAIN = 5480059965377428096
NEXT = 5480059965377427200
SKY = ROOT.parent / "sky"


def seconds_to_centers(t, predicted):
    # A six-hour grid. Exclude all shifts within one day, including exactly one day.
    slots = np.arange(
        int(np.ceil((np.nanmin(t) - predicted) * 4)),
        int(np.floor((np.nanmax(t) - predicted) * 4)) + 1,
    )
    slots = sorted({int(j) for j in slots if abs(j) > 4} | {0})
    return np.array(slots, int)


def position(star, year):
    base = SkyCoord(star.ra, star.dec, unit="deg")
    angle = np.arctan2(star.pmra, star.pmdec) * u.rad
    return base.directional_offset_by(
        angle, (year - 2017.5) * np.hypot(star.pmra, star.pmdec) * u.mas
    )


def calibration():
    stars = pd.read_csv(SKY / "nearby.csv").set_index(["target", "source_id"])
    q = pd.read_csv(SKY / "ranked.csv").set_index("source_id").loc[MAIN]
    mag = q.phot_g_mean_mag + np.polyval([-0.00522555, 0.0891337, -0.633923, 0.0324473], q.bp_rp)
    return q, stars.loc[(MAIN, NEXT)], q.g_loss * 10 ** (0.4 * (20.44 - mag))


def clock(t, coord):
    with np.load(ROOT.parents[1] / "footprints" / "trajectory.npz") as f:
        v = f["state"]
    orbit = CubicHermiteSpline(v[:, 0], v[:, 1:4], v[:, 4:7], axis=0, extrapolate=False)
    return t + orbit(t) @ coord.cartesian.xyz.value / c.to_value(u.au / u.day)


def read_fits(n, s, ccd):
    with zipfile.ZipFile(filename(s)) as z:
        names = [a for a in z.namelist() if a.endswith(".fits")]
        assert len(names) == 1
        raw = z.read(names[0])
    center = EPOCH + n * PERIOD
    target, neighbor, rate = calibration()
    year = Time(2457000, center, format="jd", scale="tdb").jyear
    coord = position(target, year)
    with fits.open(io.BytesIO(raw), memmap=False) as ff:
        p, h = ff[0].header, ff[1].header
        assert (p["SECTOR"], p["CAMERA"], p["CCD"]) == (s, 4, ccd)
        assert h["BJDREFI"] + h["BJDREFF"] == 2457000 and h["TIMESYS"] == "TDB"
        assert abs(h["TIMEDEL"] * 86400 - 200) < 0.001 and h["TIMEPIXR"] == 0.5
        assert h["TUNIT2"] == "d" and h["TUNIT5"] == h["TUNIT6"] == "e-/s"
        w = WCS(ff[2].header)
        (x, y), (nx, ny) = w.all_world2pix(
            [[a.ra.deg, a.dec.deg] for a in (coord, position(neighbor, year))], 0
        )
        assert max(abs(x - 6), abs(y - 6)) < 1.6
        series = ff[1].data
        t0 = series["TIME"].astype(float) - series["TIMECORR"].astype(float)
        t = clock(t0, coord)
        assert np.all(np.diff(t[np.isfinite(t)]) > 0)
        mask = series["QUALITY"].astype(np.int32)
        f = series["FLUX"].astype(float)
        e = series["FLUX_ERR"].astype(float)
    url = requests.Request("GET", MAST, params=params(s)).prepare().url
    meta = {
        "sector": s,
        "cycle": n,
        "camera": 4,
        "ccd": ccd,
        "center": center,
        "x": x,
        "y": y,
        "other_x": nx,
        "other_y": ny,
        "rate": rate,
        "total": len(t),
        "url": url,
        "product": names[0],
        "sha256": hashlib.sha256(raw).hexdigest(),
    }
    return meta, t0, t, mask, f, e


def extract(n, s, ccd):
    meta, t0, t, flags, f, e = read_fits(n, s, ccd)
    y, x = np.indices((13, 13))
    x = x - meta["x"]
    y = y - meta["y"]
    r = np.hypot(x, y)
    ring = (r > 3) & (r <= 5.9)
    weight = np.stack((np.ones_like(x), x, y), axis=-1)
    pinv = np.linalg.pinv(weight[ring])
    # Pixels outside the analysis area have no bearing on the decisions.
    region = (r <= 2.4) | ring
    valid = (np.isfinite(f) & np.isfinite(e) & (e > 0))[:, region].all(axis=1)
    use = (flags == 0) & np.isfinite(t) & valid
    meta.update(
        usable=int(use.sum()),
        sky_pixels=int(ring.sum()),
        missing_time=int(sum(~np.isfinite(t))),
        flagged=int(sum(np.isfinite(t) & (flags != 0))),
        invalid=int(sum(np.isfinite(t) & (flags == 0) & ~valid)),
    )
    flux = f[use]
    err = e[use]
    flux[:, ~region] = 0
    diff = flux - np.median(flux, axis=0)
    sky = np.median(flux[:, ring], axis=1)
    fit = diff[:, ring] @ pinv.T
    med = np.median(diff[:, ring], axis=1)
    shape = np.exp(-0.5 * (r / 0.9) ** 2)
    fake = shape * (meta["rate"] / shape.sum())
    # The median is nonlinear. Preserve the exact response of each aperture's sky.
    med_inj = np.median(diff[:, ring] - fake[ring], axis=1)
    sky_inj = np.median(flux[:, ring] - fake[ring], axis=1)
    value = []
    error = []
    for rad in [1.5, 2.0]:
        ap = r <= rad
        v = weight[ap].sum(axis=0)
        skyweights = v @ pinv
        aperture = diff[:, ap].sum(axis=1)
        value.extend([aperture - fit @ v, aperture - ap.sum() * med])
        var = (err[:, ap] ** 2).sum(axis=1)
        var_sky = (err[:, ring] ** 2) @ (skyweights**2)
        var_med = np.median(err[:, ring] ** 2, axis=1) * ap.sum() ** 2 * np.pi / (2 * ring.sum())
        error.extend([np.sqrt(var + var_sky), np.sqrt(var + var_med)])
    # Keep compact inputs. A stack is the mean of the two flank means minus
    # the mean inside the fixed four-hour box, before either sky correction.
    slots = seconds_to_centers(t, meta["center"])
    stamps = []
    for step in slots:
        lag = (t[use] - meta["center"] - step * 0.25) * 24
        before = (lag >= -12) & (lag <= -4)
        after = (lag >= 4) & (lag <= 12)
        event = abs(lag) <= 2
        if min(before.sum(), after.sum(), event.sum()) < 36:
            stamps.append(np.full((13, 13), np.nan))
            continue
        stamps.append((diff[before].mean(0) + diff[after].mean(0)) / 2 - diff[event].mean(0))
    reduced = {
        "obs": t0,
        "bjd": t,
        "quality": flags,
        "valid": valid,
        "sky": sky,
        "sky_inj": sky_inj,
        "med": med.astype("f4"),
        "med_inj": med_inj.astype("f4"),
        "values": np.column_stack(value).astype("f4"),
        "errors": np.column_stack(error).astype("f4"),
        "slots": slots,
        "stacks": np.asarray(stamps, dtype="f4"),
    }
    return meta, reduced


def run():
    locked = pd.read_csv(ROOT.parent / "south" / "locked.csv")
    one = locked[locked.sign == 1].iloc[0]
    assert (
        abs(one.period - PERIOD) < 1e-12 and one.epoch == EPOCH and abs(one.width - 1 / 6) < 1e-10
    )
    files = []
    source = {}
    for n, s, camera_ccd in CASES:
        meta, data = extract(n, s, camera_ccd)
        files.append(meta)
        for k, a in data.items():
            source[f"s{s}_{k}"] = a
        print("sector", s, "accepted", meta["usable"], "windows", len(data["slots"]), flush=True)
    np.savez_compressed(ROOT / "measurements.npz", **source)
    pd.DataFrame(files).to_csv(ROOT / "files.csv", index=False)


if __name__ == "__main__":
    run()
