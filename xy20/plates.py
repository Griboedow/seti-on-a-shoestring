"""Measure Mayall centroids relative to Gaia DR3 and screen one DECam exposure."""

import hashlib

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.optimize import least_squares

from vectors import ROOT, SCRATCH

FIELDS = {"695": ("kp", 165.385, 37.650), "W84": ("ct", 35.1277, -6.6175)}


def gaia(station):
    label, ra, dec = FIELDS[station]
    dest = SCRATCH / f"gaia_{label}.resp"
    if not dest.exists():
        p = {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": f"SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.175)) AND phot_g_mean_mag<20.8",
        }
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync", params=p, timeout=100
        )
        r.raise_for_status()
        dest.write_bytes(r.content)
    return pd.read_csv(dest, dtype={"source_id": str}).sort_values("source_id")


def at_observation(df, jd):
    t = Time(jd, format="jd", scale="utc")
    dt = t.tdb.jyear - 2016.0
    earth = get_body_barycentric("earth", t).xyz.to_value("au")
    a, b = np.deg2rad(df[["ra", "dec"]].to_numpy().T)
    east = np.column_stack([-np.sin(a), np.cos(a), np.zeros_like(a)])
    north = np.column_stack([-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)])
    ra = df.ra + (df.pmra * dt - df.parallax * (east @ earth)) / 3.6e6 / np.cos(b)
    dec = df.dec + (df.pmdec * dt - df.parallax * (north @ earth)) / 3.6e6
    return ra.to_numpy(), dec.to_numpy()


def fetch(row):
    path = SCRATCH / row.filename
    if not path.exists():
        tmp = path.with_suffix(".tmp")
        with requests.get(row.url, timeout=120, stream=True) as resp:
            resp.raise_for_status()
            with tmp.open("wb") as fh:
                for chunk in resp.iter_content(2**19):
                    fh.write(chunk)
        with tmp.open("rb") as f:
            assert hashlib.file_digest(f, "md5").hexdigest() == row.md5
        tmp.rename(path)
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "md5").hexdigest() == row.md5
    return path


def stamp(im, x, y, r):
    i, j = round(x), round(y)
    return im[j - r : j + r + 1, i - r : i + r + 1].astype(float)


def centroid(im, x, y, moffat=False):
    """Fit a constant sky and a positive elliptical source. Coordinates are zero based."""
    box = stamp(im, x, y, 10)
    if box.shape != (21, 21) or not np.isfinite(box).all():
        return {}
    yy, xx = np.mgrid[-10:11, -10:11]
    bg = np.median(box)
    noise = 1.4826 * np.median(abs(box - bg))
    if noise <= 0:
        return {}
    start = np.where(np.hypot(xx, yy) < 3.2, box, -np.inf)
    j, i = np.unravel_index(start.argmax(), box.shape)
    p0 = [bg, max(noise, start.max() - bg), i - 10, j - 10, 1.7, 1.7, 0]

    def errs(p):
        c, amp, dx, dy, sx, sy, rho = p
        u, w = (xx - dx) / sx, (yy - dy) / sy
        r2 = (u * u + w * w - 2 * rho * u * w) / (1 - rho * rho)
        psf = (1 + r2 / 6) ** (-3) if moffat else np.exp(-r2 / 2)
        return ((box - c - amp * psf) / noise).ravel()

    f = least_squares(
        errs,
        p0,
        bounds=(
            [-np.inf, 0, -5, -5, 0.65, 0.65, -0.8],
            [np.inf, np.inf, 5, 5, 5, 5, 0.8],
        ),
        max_nfev=100,
    )
    c, amp, dx, dy, sx, sy, rho = f.x
    se = np.sqrt(np.diag(np.linalg.pinv(f.jac.T @ f.jac))) * max(1, np.std(f.fun))
    return {
        "x": round(x) + dx,
        "y": round(y) + dy,
        "sx": sx,
        "sy": sy,
        "rho": rho,
        "bg": c,
        "amp": amp,
        "noise": noise,
        "peak_snr": amp / noise,
        "se_x": se[2],
        "se_y": se[3],
        "resid_std": np.std(f.fun),
    }


def seeing_position(w, fit, ra, dec):
    ra_im, dec_im = w.all_pix2world([[fit["x"], fit["y"]]], 0)[0]
    return np.array([(ra_im - ra) * np.cos(np.deg2rad(dec)), dec_im - dec]) * 3600


def plate(im, w, row):
    cat = gaia(row.station)
    cat = cat.loc[(cat.ruwe < 1.4) & (cat.phot_g_mean_mag > 14)].copy()
    ra, dec = at_observation(cat, row.jd)
    X, Y = w.all_world2pix(ra, dec, 0)
    x0, y0 = w.all_world2pix([[row.ra_obs, row.dec_obs]], 0)[0]
    print("target", row.filename, x0, y0)
    target = centroid(im, x0, y0)
    print(target)
    target_alt = centroid(im, x0, y0, True)
    residual = seeing_position(w, target, row.ra_obs, row.dec_obs)
    alternate = seeing_position(w, target_alt, row.ra_obs, row.dec_obs)
    entries = []
    for src, x, y, a, b in zip(cat.itertuples(), X, Y, ra, dec, strict=True):
        if not (
            12 < x < im.shape[1] - 12
            and 12 < y < im.shape[0] - 12
            and np.hypot(x - x0, y - y0) < 1700
        ):
            continue
        fit = centroid(im, x, y)
        if not fit:
            continue
        dr, dd = seeing_position(w, fit, a, b)
        entries.append(
            dict(
                filename=row.filename,
                source_id=src.source_id,
                g=src.phot_g_mean_mag,
                bp_rp=src.bp_rp,
                ruwe=src.ruwe,
                ra_ref=a,
                dec_ref=b,
                x_ref=x,
                y_ref=y,
                dra=dr,
                ddec=dd,
                **fit,
            )
        )
    stars = pd.DataFrame(entries)
    accepted = (
        (stars.peak_snr > 10)
        & (stars.sx.between(0.85, 3.8))
        & (stars.sy.between(0.85, 3.8))
        & (stars.se_x < 0.25)
        & (stars.se_y < 0.25)
    )
    plane = np.column_stack(
        [np.ones(len(stars)), (stars.x - x0) / 1000, (stars.y - y0) / 1000]
    )
    shift = stars[["dra", "ddec"]].to_numpy()
    print("initial accepted", accepted.sum())
    for _ in range(4):
        assert accepted.sum() >= 8
        c = np.linalg.lstsq(plane[accepted], shift[accepted], rcond=None)[0]
        r = shift - plane @ c
        scatter = np.maximum(0.015, 1.4826 * np.median(abs(r[accepted]), axis=0))
        accepted = accepted & (np.linalg.norm(r / scatter, axis=1) < 4)
    B = plane[accepted]
    c = np.linalg.lstsq(B, shift[accepted], rcond=None)[0]
    r = shift - plane @ c
    lev = np.diag(B @ np.linalg.pinv(B))
    loo = r[accepted] / (1 - lev[:, None])
    rms = np.sqrt(np.mean(loo**2, axis=0))
    stars["used"] = accepted
    stars[["res_e", "res_n"]] = r
    stars.loc[accepted, ["loo_e", "loo_n"]] = loo
    near = accepted & (np.linalg.norm(plane[:, 1:], axis=1) < 0.8)
    constant = np.median(shift[near], axis=0)
    print(
        "stars",
        len(stars),
        accepted.sum(),
        near.sum(),
        "Gaia correction",
        c[0],
        "LOO",
        rms,
    )
    print(
        "residual before, after, moffat, offset-only",
        residual,
        residual - c[0],
        alternate - c[0],
        residual - constant,
    )
    result = dict(
        filename=row.filename,
        station=row.station,
        jd=row.jd,
        n_used=int(accepted.sum()),
        n_near=int(near.sum()),
        x_ref=x0,
        y_ref=y0,
        **target,
        raw_e=residual[0],
        raw_n=residual[1],
        corr_e=c[0, 0],
        corr_n=c[0, 1],
        loo_rms_e=rms[0],
        loo_rms_n=rms[1],
        jpl_ra=residual[0] - c[0, 0],
        jpl_dec=residual[1] - c[0, 1],
        moffat_e=alternate[0] - c[0, 0],
        moffat_n=alternate[1] - c[0, 1],
        constant_e=residual[0] - constant[0],
        constant_n=residual[1] - constant[1],
    )
    return result, stars


def raw_plate(hdu, row):
    """Match Gaia offset in a raw amplifier and fit local two-dimensional distortion."""
    from scipy.ndimage import gaussian_filter, maximum_filter
    from scipy.spatial import cKDTree

    im = hdu.data[:, :1024].astype(float)
    hdr = hdu.header
    # The raw IRAF ZPX description is used only for a coarse tangent-plane seed.
    w = WCS(
        {
            k: v
            for k, v in hdr.items()
            if k.startswith(("CD1_", "CD2_", "CRVAL", "CRPIX"))
        }
        | {"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"}
    )
    sm = gaussian_filter(im, 1.5) - gaussian_filter(im, 8)
    sd = 1.4826 * np.median(abs(sm - np.median(sm)))
    yy, xx = np.where((sm > 12 * sd) & (sm == maximum_filter(sm, 11)))
    cat = gaia(row.station)
    ra, dec = at_observation(cat, row.jd)
    sx, sy = w.all_world2pix(ra, dec, 0)
    subset = (sx > -300) & (sx < 1400) & (sy > -300) & (sy < 4350)
    pred = np.column_stack([sx[subset], sy[subset]])
    peaks = np.column_stack([xx, yy])
    delta = (peaks[:, None, :] - pred[None, :, :]).reshape(-1, 2)
    bins = np.arange(-400, 402, 4)
    hist, xb, yb = np.histogram2d(*delta.T, bins=[bins, bins])
    k, l = np.unravel_index(hist.argmax(), hist.shape)
    tree = cKDTree(peaks)
    distance, idx = tree.query(pred + [xb[k] + 2, yb[l] + 2])
    M = np.column_stack([np.ones(len(pred)), pred])
    for tol in (25, 12, 6, 3, 2):
        ok = distance < tol
        T = np.linalg.lstsq(M[ok], peaks[idx[ok]], rcond=None)[0]
        distance, idx = tree.query(M @ T)
    x0, y0 = np.r_[1, w.all_world2pix([[row.ra_obs, row.dec_obs]], 0)[0]] @ T
    target = centroid(im, x0, y0)
    alt = centroid(im, x0, y0, True)
    entries = []
    for j in np.flatnonzero(distance < 4):
        x, y = peaks[idx[j]]
        if not (12 < x < 1012 and 12 < y < 4084):
            continue
        i = np.flatnonzero(subset)[j]
        src = cat.iloc[i]
        fit = centroid(im, float(x), float(y))
        if not fit:
            continue
        dx = (ra[i] - row.ra_obs) * np.cos(np.deg2rad(row.dec_obs)) * 3600
        dy = (dec[i] - row.dec_obs) * 3600
        entries.append(
            dict(
                filename=row.filename,
                source_id=src.source_id,
                g=src.phot_g_mean_mag,
                bp_rp=src.bp_rp,
                ruwe=src.ruwe,
                ra_ref=ra[i],
                dec_ref=dec[i],
                gaia_e=dx,
                gaia_n=dy,
                **fit,
            )
        )
    stars = pd.DataFrame(entries)
    origin = np.array([target["x"], target["y"]])

    def poly(xy):
        X, Y = ((xy - origin) / 1000).T
        return np.column_stack([np.ones(len(X)), X, Y, Y**2, X * Y, X**2])

    A = poly(stars[["x", "y"]].to_numpy())
    sep = np.linalg.norm(A[:, 1:3], axis=1)
    gaia_sky = stars[["gaia_e", "gaia_n"]].to_numpy()
    valid = (stars.ruwe < 1.4) & (stars.peak_snr > 10) & (stars.sy < 2.2)
    used = valid & (sep < 1)
    B = A[used]
    assert len(B) >= 12
    c = np.linalg.lstsq(B, gaia_sky[used], rcond=None)[0]
    loo = (B @ c - gaia_sky[used]) / (1 - np.diag(B @ np.linalg.pinv(B))[:, None])
    rms = np.sqrt(np.mean(loo**2, axis=0))
    stars["used"] = used
    stars.loc[used, ["loo_e", "loo_n"]] = loo
    local = valid & (sep < 0.8)
    smaller = np.linalg.lstsq(A[local], gaia_sky[local], rcond=None)[0][0]
    alt_pos = (poly(np.array([[alt["x"], alt["y"]]])) @ c)[0]
    result = dict(
        filename=row.filename,
        station=row.station,
        jd=row.jd,
        n_used=int(used.sum()),
        n_near=int(local.sum()),
        x_ref=x0,
        y_ref=y0,
        **target,
        loo_rms_e=rms[0],
        loo_rms_n=rms[1],
        jpl_ra=c[0, 0],
        jpl_dec=c[0, 1],
        moffat_e=alt_pos[0],
        moffat_n=alt_pos[1],
        smaller_e=smaller[0],
        smaller_n=smaller[1],
    )
    print("raw plate", result)
    return result, stars


def low_signal(im, w, row):
    """Fixed-position filter at DECam's predicted location. No maximization."""
    from scipy.ndimage import gaussian_filter

    x, y = w.all_world2pix([[row.ra_obs, row.dec_obs]], 0)[0]
    box = stamp(im, x, y, 70)
    smooth = gaussian_filter(box - np.median(box), sigma=2.8)
    med = np.median(smooth)
    noise = 1.4826 * np.median(abs(smooth - med))
    value = smooth[70, 70]
    return {
        "filename": row.filename,
        "x": x,
        "y": y,
        "box_radius_pix": 70,
        "sigma_pix": 2.8,
        "filtered_at_predicted_pix": value,
        "median": med,
        "robust_scatter": noise,
        "local_contrast": (value - med) / noise,
        "fraction_above": np.mean(smooth >= value),
    }


def run():
    measurements = []
    references = []
    images = pd.read_csv(ROOT / "images.csv", dtype={"station": str})
    weak = []
    for row in images.itertuples():
        with fits.open(fetch(row)) as hd:
            h = hd[0].header
            print(h["PROPID"], h["DATE-OBS"], h["EXPTIME"])
            assert (
                abs((Time(h["DATE-OBS"]).jd - row.jd) * 86400 + h["EXPTIME"] / 2) < 0.01
            )
            ccd = hd[row.ext]
            if row.station == "W84":
                weak.append(low_signal(ccd.data, WCS(ccd.header), row))
                continue
            if "_ori." in row.filename:
                meas, refs = raw_plate(ccd, row)
            else:
                meas, refs = plate(ccd.data, WCS(ccd.header), row)
            assert meas["peak_snr"] > 10
            meas["ra_deg"] = row.ra_obs + meas["jpl_ra"] / 3600 / np.cos(
                np.deg2rad(row.dec_obs)
            )
            meas["dec_deg"] = row.dec_obs + meas["jpl_dec"] / 3600
            meas["start_lag_s"] = (h["MJDSTART"] - h["MJD-OBS"]) * 86400
            vel = np.array([row.dra, row.ddec]) / 3600
            off = np.array([meas["jpl_ra"], meas["jpl_dec"]])
            meas["clock_fit_s"] = vel @ off / (vel @ vel)
            meas["across_arcsec"] = np.linalg.norm(off - vel * meas["clock_fit_s"])
        measurements.append(meas)
        references.append(refs)
    pd.DataFrame(measurements).to_csv(ROOT / "measurements.csv", index=False)
    pd.DataFrame(weak).to_csv(ROOT / "decam.csv", index=False)
    pd.concat(references).to_csv(ROOT / "stars.csv", index=False)


if __name__ == "__main__":
    run()
