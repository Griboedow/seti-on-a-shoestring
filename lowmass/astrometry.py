"""Compare the fitted position to the field along the normal to the pair axis."""

import json

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from acquire import file_for
from extract import field, propagate
from forecast import DEC, RA, ROOT, SCR
from score import WINDOWS, mad

CACHE = SCR / "astro"
CACHE.mkdir(exist_ok=True)
OLD = propagate(Time(2010.20, format="jyear"))[0]


def references():
    g = pd.read_csv(SCR / "field_gaia.csv", dtype={"source_id": str})
    w = Table.read(SCR / "field_allwise_p3as_psd.tbl", format="ascii.ipac").to_pandas()

    def xy(t):
        return (t[["ra", "dec"]].to_numpy() - [RA, DEC]) * [
            3600 * np.cos(np.deg2rad(DEC)),
            3600.0,
        ]

    s = w.loc[(w.w1mpro < 12.5) & (w.dist > 30) & (w.dist < 378)]
    sep, j = cKDTree(xy(g)).query(xy(s))
    near = cKDTree(xy(w[w.w1mpro < 14.5])).query(xy(s), k=2)[0][:, 1]
    d = g.iloc[j].copy()
    d["separation"] = sep
    d["W1"] = s.w1mpro.values
    d["next_arcsec"] = near
    return (
        d.loc[(d.separation < 1) & (d.next_arcsec >= 20) & (d.ruwe < 1.3)]
        .dropna(subset=["pmra", "pmdec", "parallax"])
        .reset_index(drop=True)
    )


def places(d, t):
    v = d[["ra", "dec"]].to_numpy().copy()
    a, b = np.deg2rad(v.T)
    px, py, pz = get_body_barycentric("earth", t).xyz.to_value("au")
    p = np.column_stack(
        [
            -np.sin(a) * px + np.cos(a) * py,
            -np.cos(a) * np.sin(b) * px - np.sin(a) * np.sin(b) * py + np.cos(b) * pz,
        ]
    )
    v += (
        d[["pmra", "pmdec"]].to_numpy() * (t.jyear - 2016.0)
        - d.parallax.to_numpy()[:, None] * p
    ) / (np.column_stack([np.cos(b), np.ones(len(d))]) * 3.6e6)
    return v


def one(r, d):
    with fits.open(file_for(r.key)) as hd:
        h = hd["IMAGE"].header
        t = Time(h["MJD-AVG"], format="mjd", scale="utc")
        w = WCS(h, hd).celestial
        sky = np.vstack([propagate(t), places(d, t)])
        points = w.all_world2pix(sky, 0)
        wave = WCS(h, hd, key="W").wcs_pix2world(points, 0)
        old = w.all_world2pix([OLD], 0)[0]
        pair = field(hd, w, sky, points, wave, "pair", displace=old)
        if not pair["accepted"]:
            return None

        def mas(p):
            return p * np.array([np.cos(np.deg2rad(DEC)), 1]) * 3.6e6

        vec = mas(sky[1] - sky[0])
        normal = np.array([vec[1], -vec[0]]) / np.linalg.norm(vec)

        def shift(i, row):
            p = points[i] + [row["dx"], row["dy"]]
            return mas(w.all_pix2world([p], 0)[0] - sky[i])

        delta = shift(0, pair)
        ref = {}
        for i, k in enumerate(d.source_id, start=5):
            item = field(hd, w, sky, points, wave, i)
            if item["accepted"]:
                ref[k] = shift(i, item)
        if len(ref) < 5:
            return None
        controls = np.array(list(ref.values()))
        zero = np.median(controls, axis=0)
        y = {
            "key": r.key,
            "mjd": t.mjd,
            "release": r.release,
            "det": r.det,
            "wave": wave[0, 0],
            "n_ref": len(ref),
            "old_mas": mas(OLD - sky[0]) @ normal,
            "offset_mas": (delta - zero) @ normal,
            "frame_scatter_mas": mad(controls @ normal),
        }
        for tag in ["cool", "warm", "fraction"]:
            found = points[0] + np.array([pair["dx"], pair["dy"]])
            moved, base = w.all_pix2world([found + pair[tag], found], 0)
            y[tag + "_mas"] = mas(moved - base) @ normal
        for i, (k, a) in enumerate(ref.items()):
            val = (a - np.median(np.delete(controls, i, axis=0), axis=0)) @ normal
            y["ref_" + k] = val
        return y


def main():
    q = pd.read_csv(ROOT / "selection.csv")
    d = references()
    rows = []
    for r in q.itertuples():
        if not file_for(r.key).exists():
            continue
        p = CACHE / (r.key + ".json")
        if not p.exists():
            p.write_text(json.dumps(one(r, d)))
        rows.append(json.loads(p.read_text()))
    loc = ROOT if len(rows) == len(q) else SCR
    v = pd.DataFrame([a for a in rows if a is not None])
    summary = []
    checks = []
    for rel, g in v.groupby("release"):
        for band, (det, lo, hi) in WINDOWS.items():
            z = g[(g.det == det) & g.wave.between(lo, hi)]
            if not len(z):
                continue
            refcols = [
                a
                for a in z.columns
                if a.startswith("ref_") and z[a].count() >= max(2, len(z) // 2)
            ]
            dref = z[refcols].median()
            for a, val in dref.items():
                checks.append(
                    {
                        "release": rel,
                        "window": band,
                        "id": a[4:],
                        "n": z[a].count(),
                        "median_mas": val,
                    }
                )
            result = {
                "release": rel,
                "window": band,
                "n": len(z),
                "offset_mas": z.offset_mas.median(),
                "frame_mad_mas": mad(z.offset_mas),
                "n_controls": len(dref),
                "controls_mad_mas": mad(dref) if len(dref) > 1 else np.nan,
                "min_control_mas": dref.min(),
                "max_control_mas": dref.max(),
                "cool_mas": z.cool_mas.median(),
                "warm_mas": z.warm_mas.median(),
                "fraction_mas": z.fraction_mas.median(),
                "old_mas": z.old_mas.median(),
            }
            summary.append(result)
    stats = pd.DataFrame(summary)
    for name, y in [
        ("registration_stars", d),
        ("registration_checks", pd.DataFrame(checks)),
        ("astrometry", v.loc[:, ~v.columns.str.startswith("ref_")]),
        ("astrometry_summary", stats),
    ]:
        y.to_csv(
            loc / (name + ".csv"),
            index=False,
            float_format="%.11g",
            lineterminator="\n",
        )
    print(stats.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
