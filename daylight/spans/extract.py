"""Re-reduce the same 16 complete, calibrated TESS movies at fixed coordinates."""

import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated" / "baseline"
sys.path.insert(0, str(OLD.parent / "sky"))
from cutouts import product
from measure import residual


def series(r, info):
    path = OLD / "scratch" / f"s{r.sector}_{r.source_id}.zip"
    assert sha256(path.read_bytes()).hexdigest() == info.zip_sha256
    m = product(r, OLD, None, True)
    y, x = np.indices((21, 21))
    x, y = x - m["x"], y - m["y"]
    radius = np.hypot(x, y)
    ap = radius <= 2
    kernel = np.exp(-0.5 * (radius / 0.9) ** 2)
    color = r.bp_rp
    mag = (
        r.phot_g_mean_mag
        - 0.00522555 * color**3
        + 0.0891337 * color**2
        - 0.633923 * color
        + 0.0324473
    )
    expected = r.g_loss * 10 ** (0.4 * (20.44 - mag)) * kernel[ap].sum() / kernel.sum()
    flux = m["flux"].astype(float)
    err = m["err"].astype(float)
    valid = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    flux[~valid] = np.nan
    center = valid[:, radius <= 3].all(1)
    use = (m["quality"] == 0) & center & np.isfinite(m["t"])
    ref = np.median(flux[use], axis=0)
    gy, gx = np.gradient(ref)
    design = np.stack([np.ones_like(x), x, y, ref - np.nanmedian(ref), gx, gy], axis=-1)
    annulus = (radius > 3) & (radius < 9.5) & np.isfinite(design).all(2)
    assert np.isfinite(design[ap]).all()
    sky = (valid & annulus).sum(axis=(1, 2))
    clean = np.where(use & (sky >= 100))[0]
    simple = np.full(len(flux), np.nan)
    fitted = simple.copy()
    field = []
    if r.source_id == 2253088376890879488:
        masks = [ap] + [
            abs((x + 1j * y) - 7 * np.exp(theta * 1j)) <= 2 for theta in np.arange(8) * np.pi / 4
        ]
        hours = 24 * (m["t"] - r.tdb)
        segment = np.cumsum(np.r_[False, np.diff(hours) > 12])
        member = segment == segment[np.nanargmin(abs(hours))]
    for i in clean:
        mask = annulus & valid[i]
        diff = flux[i] - ref
        fit = residual(flux[i], err[i], ref, design, mask)
        if fit is not None:
            simple[i] = diff[ap].sum() - ap.sum() * np.median(diff[mask])
            fitted[i] = fit[0][ap].sum()
            if r.source_id == 2253088376890879488 and member[i]:
                sky_level = np.median(diff[mask])
                for k, zone in enumerate(masks):
                    if np.isfinite(fit[0][zone]).all():
                        field.append(
                            [
                                i,
                                k,
                                hours[i],
                                diff[zone].sum() - zone.sum() * sky_level,
                                fit[0][zone].sum(),
                            ]
                        )
    if field:
        curve = pd.DataFrame(field, columns=["index", "aperture", "hours", "simple", "fitted"])
        curve.to_csv(
            ROOT / "field.csv.gz",
            index=False,
            float_format="%.14g",
            compression={"method": "gzip", "mtime": 0},
        )
        ref = curve[abs(curve.hours) > 72].groupby("aperture")[["simple", "fitted"]].median()
        inside = curve[abs(curve.hours) <= 36].groupby("aperture")[["simple", "fitted"]].median()
        comparison = (ref - inside) / expected
        comparison.to_csv(ROOT / "comparison.csv", float_format="%.14g")
        print(comparison, 1 / r.g_loss, flush=True)
    return pd.DataFrame(
        {
            "source_id": r.source_id,
            "sector": r.sector,
            "index": np.arange(len(flux)),
            "hours": 24 * (m["t"] - r.tdb),
            "quality": m["quality"],
            "central_valid": center,
            "sky_pixels": sky,
            "expected": expected,
            "simple": simple,
            "fitted": fitted,
        }
    )


def run():
    manifest = pd.read_csv(OLD / "files.csv").set_index("source_id")
    curves = []
    for r in pd.read_csv(OLD / "ranked.csv").itertuples():
        d = series(r, manifest.loc[r.source_id])
        print(r.source_id, len(d), d.fitted.count(), flush=True)
        curves.append(d)
    pd.concat(curves, ignore_index=True).to_csv(
        ROOT / "curves.csv.gz",
        index=False,
        float_format="%.15g",
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    run()
