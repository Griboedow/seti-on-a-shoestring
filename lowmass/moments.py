"""First moments of simultaneous images without template fitting or deblending."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

from acquire import file_for
from astrometry import places, references
from extract import RATIO, propagate
from forecast import DEC, ROOT
from score import mad

RADII = (2.0, 2.5, 3.0)
U, V = np.meshgrid(*[(np.arange(12) + 0.5) / 12.0 - 0.5] * 2)


def center(a, valid, pos, extra):
    y, x = np.mgrid[
        round(pos[1]) - 8 : round(pos[1]) + 9, round(pos[0]) - 8 : round(pos[0]) + 9
    ]
    inside = (y >= 0) & (y < a.shape[0]) & (x >= 0) & (x < a.shape[1])
    y, x = y[inside], x[inside]
    good = valid[y, x]
    y, x = y[good], x[good]
    dx, dy = x - pos[0], y - pos[1]
    d = np.hypot(dx, dy)
    ann = (d >= 4.7) & (d < 7.5)
    if extra is not None:
        ann &= np.hypot(x - extra[0], y - extra[1]) > 1.65
    if ann.sum() < 45:
        return {}
    z = a[y, x].astype(float)
    flux = z - np.median(z[ann])
    q = d <= 3.75
    x_sub = dx[q, None] + U.ravel()
    y_sub = dy[q, None] + V.ravel()
    r2 = x_sub**2 + y_sub**2
    offsets = {}
    for radius in RADII:
        m = r2 < radius**2
        if m.sum() / U.size < 0.98 * np.pi * radius**2:
            continue
        w = flux[q, None] * m
        if w.sum() <= 0:
            continue
        offsets[radius] = np.array([(x_sub * w).sum(), (y_sub * w).sum()]) / w.sum()
    return offsets


def one(key, d):
    with fits.open(file_for(key)) as hd:
        h = hd["IMAGE"].header
        t = Time(h["MJD-AVG"], format="mjd", scale="utc")
        w = WCS(h, hd).celestial
        sky = np.vstack([propagate(t), places(d, t)])
        points = w.all_world2pix(sky, 0)
        a = hd["IMAGE"].data
        v = hd["VARIANCE"].data
        f = hd["FLAGS"].data.astype(np.int64)
        valid = np.isfinite(a + v) & (v > 0) & ((f & ~(1 << 21)) == 0)
        origin = (points[0] * RATIO.target + points[1] * RATIO.neighbor) / (
            RATIO.target + RATIO.neighbor
        )
        metric = np.array([np.cos(np.deg2rad(DEC)), 1.0]) * 3600.0
        axis = (sky[1] - sky[0]) * metric
        result = {}
        for i, k in enumerate(["pair", *d.source_id]):
            p = origin if not i else points[i + 4]
            for rad, delta in center(a, valid, p, points[4] if not i else None).items():
                s, s0 = w.all_pix2world([p + delta, p], 0)
                offset = (s - s0) * metric
                result[(rad, k)] = offset
        return axis, result


def main():
    s = pd.read_csv(ROOT / "simultaneous.csv").query("use_twin")
    d = references()
    rows = []
    for r in s.itertuples():
        _, x = one(r.key_3, d)
        axis, y = one(r.key_6, d)
        u = axis / np.linalg.norm(axis)
        for radius in RADII:
            deltas = {
                label: ((y[(a, label)] - x[(a, label)]) @ u)
                for a, label in x.keys() & y.keys()
                if a == radius
            }
            if "pair" not in deltas:
                continue
            for name in sorted(deltas):
                controls = [
                    z for label, z in deltas.items() if label not in ("pair", name)
                ]
                if len(controls) < 5:
                    continue
                center_val = np.median(controls)
                rows.append(
                    {
                        "release": r.release,
                        "key": r.key_6,
                        "radius": radius,
                        "source": name,
                        "n_ref": len(controls),
                        "raw_arcsec": deltas[name],
                        "field_arcsec": center_val,
                        "delta_arcsec": deltas[name] - center_val,
                    }
                )
    v = pd.DataFrame(rows)
    q = (
        v.groupby(["release", "radius", "source"])
        .delta_arcsec.agg(n="size", median="median", scatter=mad)
        .reset_index()
    )
    stats = []
    for (rel, rad), g in q.groupby(["release", "radius"]):
        z = g[(g.source != "pair") & (g.n >= 3)]["median"]
        target = g[g.source == "pair"].iloc[0]
        stats.append(
            {
                "release": rel,
                "radius": rad,
                "n": target.n,
                "shift_arcsec": target["median"],
                "scatter_arcsec": target.scatter,
                "n_controls": len(z),
                "control_min": z.min(),
                "control_max": z.max(),
                "control_scatter": mad(z) if len(z) else np.nan,
            }
        )
    df = pd.DataFrame(stats)
    print(df.round(4).to_string(index=False))
    for name, obj in [
        ("moment_summary", df),
        ("moment_controls", q),
        ("moments", v[v.source == "pair"]),
    ]:
        obj.to_csv(
            ROOT / (name + ".csv"),
            index=False,
            float_format="%.10g",
            lineterminator="\n",
        )


if __name__ == "__main__":
    main()
