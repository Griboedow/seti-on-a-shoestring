"""Native-detector PSF-wing photometry, without catalog target flux series."""

import io
import re
import tarfile
import warnings
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import map_coordinates, spline_filter
from scipy.spatial import cKDTree

from prepare import ROOT, SCRATCH, TARGET, field
from shared import F0, INJECT, PK, RADII, XX, YY, apparent, save

SPACING = 8
HALF = 146
SATURATION_BITS = sum(1 << j for j in range(10, 19))
BAD_BITS = (1 << 19) - 1
warnings.filterwarnings("ignore", category=FITSFixedWarning)


@lru_cache(maxsize=2)
def grid(band):
    """Read only official PSFs, crop at 18.25 pixels and prefilter for splines."""
    result = np.full((9, 9, 2 * HALF + 1, 2 * HALF + 1), np.nan, dtype=np.float32)
    with tarfile.open(SCRATCH / f"pass2_w{band}_psf.tar.gz", "r|gz") as archive:
        for record in archive:
            token = re.search(r"-psf-wpro-09x09-(\d{2})x(\d{2})\.fits$", record.name)
            if not token:
                continue
            x, y = [int(a) - 1 for a in token.groups()]
            cut = fits.getdata(io.BytesIO(archive.extractfile(record).read())).astype(
                float
            )
            assert (
                cut.shape[0] == cut.shape[1]
                and cut.shape[0] % 2
                and cut.shape[0] > 2 * HALF
            )
            center = len(cut) // 2
            # Normalize using the full oversampled map. No aperture correction
            # is applied after masking, the fitted parameter is a PSF scale.
            cut *= SPACING**2 / cut.sum()
            z = slice(center - HALF, center + HALF + 1)
            result[y, x] = spline_filter(cut[z, z], order=3)
    assert np.isfinite(result).all()
    return result


def local_model(grid, x, y, shape):
    """Bilinear interpolation about the centers of the 9 by 9 PSF cells."""
    u, v = np.clip(9 * (np.array([x, y]) + 0.5) / np.asarray(shape)[::-1] - 0.5, 0, 8)
    i, j = min(int(u), 7), min(int(v), 7)
    a, b = u - i, v - j
    return (
        (1 - a) * (1 - b) * grid[j, i]
        + (1 - a) * b * grid[j + 1, i]
        + a * (1 - b) * grid[j, i + 1]
        + a * b * grid[j + 1, i + 1]
    ).astype(float)


def psf(model, x, y):
    return map_coordinates(
        model, [HALF + SPACING * y, HALF + SPACING * x], order=3, prefilter=False
    )


def solve(y, xx, yy, base, model):
    """Profile out linear amplitudes while iterating a bounded subpixel shift."""
    shift = np.zeros(2, dtype=float)
    eps = 0.003
    for _ in range(7):
        x1, y1 = xx - shift[0], yy - shift[1]
        p, px, mx, py, my = psf(
            model,
            x1 + np.array([[0], [-eps], [eps], [0], [0]]),
            y1 + np.array([[0], [0], [0], [-eps], [eps]]),
        )
        design = np.column_stack(
            [p, base, (px - mx) / (2 * eps), (py - my) / (2 * eps)]
        )
        coeff = np.linalg.lstsq(design, y, rcond=None)[0]
        if abs(coeff[0]) < 1e-10:
            break
        new = np.clip(shift + coeff[-2:] / coeff[0], -0.5, 0.5)
        step = np.max(np.abs(new - shift))
        shift = new
        if step < 1.0e-5:
            break
    p = psf(model, xx - shift[0], yy - shift[1])
    coeff = np.linalg.lstsq(np.column_stack([p, base]), y, rcond=None)[0]
    bg = base @ coeff[1:]
    return coeff[0], shift, bg, p, coeff[1:]


def fit_cutout(data, mask, model, x, y, neighbors, inner, injection, nearby=True):
    """Pixel coordinates are zero-based detector coordinates."""
    ix = np.rint(x).astype(int) + XX
    iy = np.rint(y).astype(int) + YY
    inside = (ix >= 0) & (ix < data.shape[1]) & (iy >= 0) & (iy < data.shape[0])
    ix, iy = ix[inside], iy[inside]
    xx, yy = ix - x, iy - y
    radius = np.hypot(xx, yy)
    flags = mask[iy, ix]
    pix = data[iy, ix]
    use = (
        (radius >= inner)
        & (radius <= 7.5)
        & np.isfinite(pix)
        & ((flags & BAD_BITS) == 0)
    )
    count = int(np.sum(use & (radius <= 3.5)))
    if count < 10 or use.sum() < 80:
        return None
    dx, dy, z = xx[use], yy[use], pix[use].astype(float)
    cols = [np.ones(len(z)), dx, dy]
    if nearby:
        cols.extend(psf(model, dx - a, dy - b) for a, b in neighbors)
    base = np.column_stack(cols)
    flux, shift, bg, p, coef = solve(z, dx, dy, base, model)
    residual = z - bg - flux * p
    if injection is None:
        added = np.nan
    else:
        modified = z + injection * (z - bg)
        added = solve(modified, dx, dy, base, model)[0]
    return {
        "raw": flux,
        "added": added,
        "shift_x": shift[0],
        "shift_y": shift[1],
        "pixels": len(z),
        "near_pixels": count,
        "n_other": len(cols) - 3,
        "neighbor_ratio": coef[3] / flux if len(cols) > 3 else np.nan,
        "sat_core": np.sum(((flags & SATURATION_BITS) != 0) & (radius < 2.0)),
        "sat_annulus": np.sum(
            ((flags & SATURATION_BITS) != 0) & (radius >= inner) & (radius <= 7.5)
        ),
        "nearest": np.min(np.hypot(dx - shift[0], dy - shift[1])),
        "max_pixel": z.max(),
        "wing_weight": p.sum(),
        "sky": coef[0],
        "residual_rms": np.sqrt(np.mean(residual**2)),
        "inj": injection,
    }


def detector(r, b):
    prefix = f"{r.scan_id}{r.frame_num:03d}-w{b}"
    data, h = fits.getdata(SCRATCH / f"{prefix}-int-1b.fits", header=True, memmap=False)
    m = fits.getdata(SCRATCH / f"{prefix}-msk-1b.fits.gz", memmap=False)
    assert m.shape == data.shape
    return data, m.astype(np.int64), h


def frame(catalog, r, b):
    data, mask, h = detector(r, b)
    # All catalog coordinates are static except this high proper motion target.
    positions = catalog[["ra", "dec"]].to_numpy().copy()
    target = catalog.designation.eq(TARGET).to_numpy()
    positions[target] = apparent(r.mjd)
    xy = WCS(h).all_world2pix(positions, 0, quiet=True)
    inframe = (
        (xy[:, 0] >= 0)
        & (xy[:, 0] < data.shape[1])
        & (xy[:, 1] >= 0)
        & (xy[:, 1] < data.shape[0])
    )
    measured = (catalog[f"w{b}sigmpro"] > 0).values
    cal = catalog[f"cal{b}"].values
    test = catalog[f"test{b}"].values
    tree = cKDTree(xy)
    out = []
    inj = INJECT[r.run, b] * np.cos(2 * np.pi * (r.phase - PK[r.run]))
    for j in np.flatnonzero(inframe & (target | cal | test)):
        x, y = xy[j]
        candidates = [
            k for k in tree.query_ball_point(xy[j], 9.0) if k != j and measured[k]
        ]
        nearby = xy[candidates] - xy[j]
        star = catalog.iloc[j]
        model = local_model(grid(b), x, y, data.shape)
        methods = dict(RADII)
        if target[j]:
            methods["no_neighbor"] = 2.0
        for key, rad in methods.items():
            fit = fit_cutout(
                data,
                mask,
                model,
                x,
                y,
                nearby,
                rad,
                inj if not cal[j] else None,
                nearby=key != "no_neighbor",
            )
            kwargs = {
                "run": r.run,
                "band": b,
                "scan_id": r.scan_id,
                "frame_num": r.frame_num,
                "phase": r.phase,
                "method": key,
                "designation": star.designation,
                "role": "target" if target[j] else "cal" if cal[j] else "test",
                "x": x,
                "y": y,
                "mag": star[f"w{b}mpro"],
                "ok": fit is not None,
            }
            out.append({**kwargs, **(fit or {})})
    d = pd.DataFrame(out)
    calibration = []
    for method in RADII:
        c = d.loc[d.method.eq(method) & d.role.eq("cal") & d.ok]
        scale = c.raw / (F0[b] * 10 ** (-0.4 * c.mag))
        center = scale.median()
        row = {
            "run": r.run,
            "band": b,
            "scan_id": r.scan_id,
            "frame_num": r.frame_num,
            "method": method,
            "n_attempts": int((d.method.eq(method) & d.role.eq("cal")).sum()),
            "n_cal": len(c),
            "counts_mjy": center,
            "magzp": h["MAGZP"],
            "ratio_mad": 1.4826 * np.median(np.abs(scale / center - 1)),
            "spread_x": c.x.std(),
            "spread_y": c.y.std(),
        }
        calibration.append(row)
    q = d.loc[~d.role.eq("cal")].copy()
    scales = pd.DataFrame(calibration).set_index("method")
    key = q.method.replace({"no_neighbor": "primary"})
    q["n_cal"] = key.map(scales.n_cal)
    q["conversion"] = key.map(scales.counts_mjy)
    q["ok"] = q.ok & (q.n_cal >= 15)
    p = q.loc[q.method.eq("primary")].copy()
    p["method"] = "header"
    p["conversion"] = 10 ** (0.4 * h["MAGZP"]) / F0[b]
    q = pd.concat((q, p), ignore_index=True)
    q["flux"] = q.raw / q.conversion
    q["flux_added"] = q.added / q.conversion
    return q, pd.DataFrame(calibration), d


def main():
    cat = field()
    stars = pd.read_csv(ROOT / "stars.csv")
    flags = ["cal1", "cal2", "test1", "test2"]
    mask = cat[flags].any(axis=1) | cat.designation.eq(TARGET)
    assert (
        cat.loc[mask, ["designation", *flags]]
        .reset_index(drop=True)
        .equals(stars[["designation", *flags]])
    )
    frames = pd.read_csv(ROOT / "frames.csv")
    phot, cal = [], []
    for r in frames.itertuples():
        for b in (1, 2):
            stem = f"{r.scan_id}{r.frame_num:03d}-w{b}"
            q, c, d = frame(cat, r, b)
            save(d, "scratch/" + stem + "-all.csv")
            phot.append(q)
            cal.append(c)
            print(stem, len(d), c.n_cal.min(), int((~q.ok).sum()), flush=True)
    photo = pd.concat(phot, ignore_index=True)
    save(pd.concat(cal), "calibration.csv")
    save(photo[~photo.ok], "losses.csv")
    save(photo[photo.ok], "photometry.csv")
    save(photo[photo.ok & photo.role.eq("target")], "target_frames.csv")


if __name__ == "__main__":
    main()
