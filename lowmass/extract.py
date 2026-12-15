"""Native-pixel SPHEREx extraction. Each file is an independent detector exposure."""

import hashlib
import json

import numpy as np
import pandas as pd
from astropy import log
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares

from acquire import file_for
from forecast import ROOT, SCR, calibration, trend

log.setLevel("ERROR")
STARS = pd.read_csv(ROOT / "stars.csv", dtype={"source_id": str}).set_index("label")
assert list(STARS.index) == ["target", "neighbor", "twin", "check"]
SKY = pd.read_csv(ROOT / "background.csv").drop_duplicates("designation")
assert len(SKY) == 1
CAL = calibration()
RATIO = 10 ** (-0.4 * (STARS.k_m - STARS.k_m.twin))
FIELDS = ("pair", "twin", "check")


def propagate(time):
    """Gaia motion and annual parallax. Observer displacement from Earth is negligible."""
    pos = STARS[["ra", "dec"]].to_numpy().copy()
    a, d = np.deg2rad(pos.T)
    e1 = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], axis=1)
    e2 = np.stack([-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)], axis=1)
    pv = get_body_barycentric("earth", time).xyz.to_value("au")
    delta = STARS[["pmra", "pmdec"]].to_numpy() * (time.jyear - 2016.0)
    delta -= STARS.parallax.to_numpy()[:, None] * np.column_stack([e1 @ pv, e2 @ pv])
    pos += delta / np.column_stack([np.cos(d), np.ones_like(a)]) / 3.6e6
    return np.vstack([pos, SKY[["ra", "dec"]].to_numpy()])


def model(xy, c, psf):
    # The ePSF already includes the pixel response. Sample, do not integrate again.
    return (
        map_coordinates(
            psf,
            ((xy - c) * 5.0 + 16.0).T[::-1],
            order=3,
            mode="constant",
            cval=0.0,
            prefilter=False,
        )
        * 25.0
    )


def profile(h, center):
    hdr = h["IMAGE"].header
    x, y = center + 1.0 - np.array([hdr["CRPIX1A"], hdr["CRPIX2A"]])
    grid = h["EPSF"].data
    k = int(np.argmin((x - grid["XCENTER"]) ** 2 + (y - grid["YCENTER"]) ** 2))
    arr = grid["EPSF"][k].astype(float)
    assert (
        h["EPSF"].header["OVSMPX"] == 5
        and arr.shape == (33, 33)
        and abs(arr.sum() - 1) < 1.0e-3
    )
    return spline_filter(arr, order=3), k


def scene(xy, center, psf, observed, sigma, shift=None):
    """For each common translation solve for free signed stellar fluxes and a sky plane."""
    sky = np.column_stack([np.ones(len(xy)), (xy - center[0]) / 6])

    def at(delta):
        return np.column_stack([*(model(xy, c + delta, psf) for c in center), sky])

    def solve(A):
        return np.linalg.lstsq(A / sigma[:, None], observed / sigma, rcond=1.0e-9)[0]

    def residual(delta):
        A = at(delta)
        return (observed - A @ solve(A)) / sigma

    if shift is None:
        fit = least_squares(residual, [0.0, 0.0], bounds=(-0.7, 0.7), max_nfev=40)
        shift = fit.x
        success = fit.success
    else:
        success = True
    A = at(shift)
    flux = solve(A)
    cov = np.linalg.pinv((A / sigma[:, None]).T @ (A / sigma[:, None]))
    rms = np.sqrt(np.mean(residual(shift) ** 2))
    return flux, shift, cov, A, rms, success


def aperture(xy, c, data, mask, extra=None):
    """Gaia-centered 2.5 pixel radius, fractional edges and an independent local sky."""
    delta = xy - c
    r = np.linalg.norm(delta, axis=1)
    good = mask & (r >= 4.7) & (r < 7.5)
    if extra is not None:
        good &= np.linalg.norm(xy - extra, axis=1) > 1.65
    if good.sum() < 45:
        return np.nan
    sky = np.median(data[good])
    sub = (np.arange(12) + 0.5) / 12 - 0.5
    u, v = np.meshgrid(sub, sub)
    pix = delta[mask & (r < 3.3)]
    weights = np.mean(
        (pix[:, 0, None] + u.ravel()) ** 2 + (pix[:, 1, None] + v.ravel()) ** 2
        < 2.5**2,
        axis=1,
    )
    if weights.sum() < 0.98 * np.pi * 2.5**2:
        return np.nan
    return float((data[mask & (r < 3.3)] - sky) @ weights)


def field(h, w, sky, points, wave, label, displace=None):
    i = {"pair": 0, "twin": 2, "check": 3}.get(label, label)
    loc = points[i]
    stars = points[[0, 1, 4]] if i == 0 else points[[i]]
    record = {
        "accepted": False,
        "x": loc[0],
        "y": loc[1],
        "wave": wave[i, 0],
        "width": wave[i, 1],
    }
    if not np.isfinite(np.r_[loc, wave[i]]).all():
        return record
    a = w.all_pix2world(loc + np.eye(2), 0) - sky[i]
    factor = (
        abs(
            np.linalg.det(
                np.deg2rad(a) * np.array([np.cos(np.deg2rad(sky[i, 1])), 1.0])
            )
        )
        * 1.0e9
    )
    yy, xx = np.indices(h["IMAGE"].data.shape)
    radius = np.hypot(xx - loc[0], yy - loc[1])
    choose = radius < 8.5
    xy = np.column_stack([xx[choose], yy[choose]])
    data = h["IMAGE"].data[choose].astype(float) * factor
    var = h["VARIANCE"].data[choose].astype(float) * factor**2
    flags = h["FLAGS"].data[choose].astype(np.int64)
    valid = np.isfinite(data + var) & (var > 0) & ((flags & ~(1 << 21)) == 0)
    use = valid & (radius[choose] <= 6.0)
    record.update(
        good_pixels=int(use.sum()), sky_pixels=int((use & (radius[choose] > 4.5)).sum())
    )
    ac = (
        (RATIO.target * points[0] + RATIO.neighbor * points[1])
        / (RATIO.target + RATIO.neighbor)
        if i == 0
        else loc
    )
    record["aperture"] = aperture(xy, ac, data, valid, points[4] if i == 0 else None)
    if use.sum() < 40 or record["sky_pixels"] < 15:
        return record
    psf, cell = profile(h, loc)
    xy = xy[use]
    obs = data[use]
    sigma = np.sqrt(var[use])
    f, shift, cov, A, rms, success = scene(xy, stars, psf, obs, sigma)
    n = 2 if i == 0 else 1
    core = A[:, :n].sum(axis=0).min()
    total = f[:n].sum()
    record.update(
        accepted=bool(success and core >= 0.85 and max(abs(shift)) < 0.45),
        cell=cell,
        core=core,
        main=f[0],
        total=total,
        err_linear=np.sqrt(cov[:n, :n].sum()),
        rms=rms,
        dx=shift[0],
        dy=shift[1],
    )
    if i == 0:
        q = trend(wave[0, 0], 346.4, CAL)
        inj = scene(xy, stars, psf, obs + q * A[:, 0], sigma)[0]
        record.update(
            neighbor=f[1],
            third=f[2],
            injected_mJy=q,
            recovered_mJy=inj[:2].sum() - total,
            neighbor_dx=stars[1, 0] - loc[0],
            neighbor_dy=stars[1, 1] - loc[1],
        )
    if i == 0 and displace is not None and record["accepted"]:
        # Move a small amount of the fitted light from A to its 2010 position.
        delta = model(xy, displace + shift, psf) - A[:, 0]
        for tag, value in [
            ("cool", trend(wave[0, 0], 301.7, CAL)),
            ("warm", q),
            ("fraction", 0.15 * total),
        ]:
            moved = scene(xy, stars, psf, obs + value * delta, sigma)[1]
            record[tag] = moved - shift
    if i == 2:
        # How much does fitting the neighbor redirect flux between sources?
        # Add a second star at the same separation and orientation as the real pair.
        simulated = np.vstack([loc, loc + points[1] - points[0]])
        add = f[0] * RATIO.neighbor / RATIO.target
        inj = scene(
            xy, simulated, psf, obs + add * model(xy, simulated[1] + shift, psf), sigma
        )[0]
        record.update(
            mock_added=add,
            mock_primary=inj[0],
            mock_companion=inj[1],
            mock_blend_error=inj[:2].sum() - add - f[0],
        )
    return record


def one(r):
    path = file_for(r.key)
    meta = json.loads(path.with_suffix(".json").read_text())
    assert meta["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    with fits.open(path) as h:
        hdr = h["IMAGE"].header
        assert hdr["TIMESYS"] == "UTC" and hdr["BUNIT"] == "MJy / sr"
        tc = Time(hdr["MJD-AVG"], format="mjd", scale="utc")
        sky = propagate(tc)
        w = WCS(hdr, h).celestial
        points = w.all_world2pix(sky, 0)
        wave = WCS(hdr, h, key="W").wcs_pix2world(points, 0)
        result = {
            "key": r.key,
            "obs_id": r.obs_id,
            "release": r.release,
            "mjd": tc.mjd,
            "det": r.det,
        }
        for label in FIELDS:
            row = field(h, w, sky, points, wave, label)
            result.update({label + "_" + k: v for k, v in row.items()})
    return result


def main():
    q = pd.read_csv(ROOT / "selection.csv")
    data = []
    for r in q.itertuples():
        if not file_for(r.key).exists():
            continue
        row = one(r)
        data.append(row)
    v = pd.DataFrame(data)
    if len(v) == len(q):
        dest = ROOT / "photometry.csv"
    else:
        dest = SCR / "preview.csv"
    v.to_csv(dest, index=False, float_format="%.10g", lineterminator="\n")
    print(
        v.groupby(["release", "det"])[
            ["pair_accepted", "twin_accepted", "check_accepted"]
        ].agg(["sum", "size"])
    )


if __name__ == "__main__":
    main()
