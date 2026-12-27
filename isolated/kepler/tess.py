"""Measure all 171 overlap positions in the reprocessed FFIs and calculate timing."""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.wcs import WCS
from k2_archive import read
from k2_measure import local, mad
from sources import ROOT, save
from tess_archive import X0, Y0, ffi, strip

C_AU_DAY = 173.144632674240
AP = np.array([1.2, 1.8, 2.4])


def quarter(u):
    return 0.5 * (u * np.sqrt(np.maximum(0, 1 - u * u)) + np.arcsin(u))


def weight(dx, dy):
    """Exact integral over each pixel, evaluated from its four corners."""
    edges = np.arange(-3.5, 4)
    a = (edges[None, :, None, None] - dx[:, None, None, None]) / AP
    b = (edges[None, None, :, None] - dy[:, None, None, None]) / AP
    x, y = np.minimum(abs(a), 1), np.minimum(abs(b), 1)
    cut = np.minimum(x, np.sqrt(1 - y * y))
    area = np.sign(a * b) * AP**2 * (cut * y + quarter(x) - quarter(cut))
    w = np.diff(np.diff(area, axis=1), axis=2)
    assert np.allclose(w.sum(axis=(1, 2)), np.pi * AP**2)
    return w


def frame(h, img, pos):
    wcs = WCS(h, fix=False)
    assert wcs.has_celestial
    xy = wcs.all_world2pix(pos, 0, quiet=False) - np.array([X0, Y0])
    x, y = xy.T
    i, j = np.rint(x).astype(int), np.rint(y).astype(int)
    assert min(i) >= 6 and max(i) < img.shape[1] - 6 and min(j) >= 6 and max(j) < img.shape[0] - 6
    dx, dy = x - i, y - j
    a = i[:, None, None] + np.arange(-6, 7)[None, :, None]
    b = j[:, None, None] + np.arange(-6, 7)[None, None, :]
    r2 = (a - x[:, None, None]) ** 2 + (b - y[:, None, None]) ** 2
    raw = img[b, a].astype(float)
    ring = (r2 >= 16) & (r2 <= 36) & np.isfinite(raw)
    sky = np.nanmedian(np.where(ring, raw, np.nan), axis=(1, 2))
    sky[ring.sum(axis=(1, 2)) < 30] = np.nan
    center = raw[:, 3:-3, 3:-3] - sky[:, None, None]
    return np.einsum("ijkl,ijk->il", weight(dx, dy), center)


def timing(tdb, pos):
    t = Time(2457000.0, tdb, format="jd", scale="tdb")
    earth = get_body_barycentric("earth", t).xyz.to_value("au")
    rays = SkyCoord(pos, unit="deg").cartesian.xyz.value
    return (earth.T @ rays) / C_AU_DAY


def extract():
    cat = pd.read_csv(ROOT / "overlap.csv")
    pos = cat[["tess_ra", "tess_dec"]].to_numpy()
    files = pd.read_csv(ROOT / "tess_files.csv.gz")
    current = files[files.release == 42]
    assert current["index"].is_unique
    selected = current[current.sha256.notna()].sort_values("index")
    assert all(selected.quality == 0) and all(selected.nframes == 900)
    indices = selected["index"].to_numpy(int)
    start, end = selected.start.to_numpy(), selected.end.to_numpy()
    assert np.all(np.diff(indices) > 0) and np.all(start[1:] >= end[:-1] - 0.000001)
    fx = np.empty((len(indices), len(cat), 3))
    for n, key in enumerate(selected.key):
        m = ffi._meta(key)
        assert m["index"] == indices[n]
        fx[n] = frame(m["h"], np.load(strip(m)), pos)
    # Corrections in seconds. A float32 preserves much better precision than
    # the omitted Earth-to-spacecraft displacement.
    corr = (timing((start + end) / 2, pos) * 86400).astype("f4")
    np.savez_compressed(
        ROOT / "tess.npz",
        epic=cat.epic.to_numpy("i4"),
        index=indices,
        seconds=corr,
        flux=fx.astype("f4"),
    )


def data():
    manifest = pd.read_csv(ROOT / "tess_files.csv.gz").set_index("index")
    manifest = manifest[manifest.sha256.notna()]
    with np.load(ROOT / "tess.npz") as z:
        epic, index, seconds, fx = (z[k] for k in ["epic", "index", "seconds", "flux"])
    rows = manifest.loc[index]
    for j, e in enumerate(epic):
        s, t = (
            rows[k].to_numpy() + 2167.0 + seconds[:, j].astype(float) / 86400
            for k in ["start", "end"]
        )
        values = fx[:, j, :].astype(float)
        base = np.column_stack([local(v, index, np.isfinite(v)) for v in values.T])
        loss = 1 - np.divide(values, base, out=np.full_like(values, np.nan), where=base > 0)
        ref = loss[np.isfinite(loss[:, 1]), 1]
        yield (
            int(e),
            {
                "index": index,
                "s": s,
                "t": t,
                "flux": values,
                "loss": loss,
                "sigma": max(mad(ref), 0.001),
                "n": len(ref),
            },
        )


def overlaps(x, lo, hi, step):
    """Match disjoint exposures to an interval centered at x."""
    a, b = x - step / 2, x + step / 2
    # Three adjacent full 30-minute FFIs suffice for a K2 cadence.
    indices = np.searchsorted(hi, a, side="right")[:, None] + np.arange(3)
    under = indices < len(hi)
    i = np.minimum(len(hi) - 1, indices)
    dt = np.where(
        under, np.maximum(0, np.minimum(b[:, None], hi[i]) - np.maximum(a[:, None], lo[i])), 0.0
    )
    return i, dt


def support():
    meta = pd.read_csv(ROOT / "space19_stars.csv.gz").set_index("epic")
    rows = []
    for epic, r in data():
        if epic not in meta.index:
            continue
        z = read(epic)
        step = meta.loc[epic, "step"]
        measured = np.isfinite(z["sap"]) & np.isfinite(z["time"])
        x = z["time"][measured]
        i, dt = overlaps(x, r["s"], r["t"], step)
        good = np.isfinite(r["loss"]).all(axis=1) & (r["n"] >= 120)
        usable = np.sum(dt * good[i], axis=1) >= 0.8 * step
        rows.append(
            {
                "epic": epic,
                "tess_frames": len(r["s"]),
                "finite_flux": np.isfinite(r["flux"][:, 1]).sum(),
                "residuals": r["n"],
                "sigma": r["sigma"],
                "k2_finite": len(x),
                "any_overlap": (dt.sum(axis=1) > 0).sum(),
                "time_coverage": (dt.sum(axis=1) >= 0.8 * step).sum(),
                "matched": usable.sum(),
            }
        )
    d = pd.DataFrame(rows)
    save(d, "tess_support.csv")
    print(d.drop(columns="epic").describe().round(5).to_string())


if __name__ == "__main__":
    extract()
    support()
