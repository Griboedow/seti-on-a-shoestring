"""Check whether the short-band centroid near the target continues the AllWISE motion."""

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from forecast import ROOT
from history import FIELDS, S, match, retrieve
from score import mad


def residuals(t):
    stars = S.loc[t.label]
    ra, dec = np.deg2rad(stars[["ra", "dec"]].to_numpy().T)
    utc = Time(t.mjd.to_numpy(), format="mjd", scale="utc")
    x, y, z = get_body_barycentric("earth", utc).xyz.to_value("au")
    xy = np.column_stack(
        [
            -np.sin(ra) * x + np.cos(ra) * y,
            -np.sin(dec) * (np.cos(ra) * x + np.sin(ra) * y) + np.cos(dec) * z,
        ]
    )
    motion = (
        stars[["pmra", "pmdec"]].to_numpy() * (utc.jyear - 2016)[:, None]
        - xy * stars.parallax.to_numpy()[:, None]
    )
    obs = (t[["ra", "dec"]].to_numpy() - stars[["ra", "dec"]].to_numpy()) * 3.6e6
    obs[:, 0] *= np.cos(dec)
    return obs - motion


def visits(q):
    d = q.loc[q.ok].copy()
    d[["east", "north"]] = residuals(d)
    m = d.pivot(
        index=["visit", "frame"], columns="label", values=["east", "north", "mjd"]
    ).dropna()
    rows = []
    for visit, sub in m.groupby(level="visit"):
        assert (sub["mjd"].max(axis=1) - sub["mjd"].min(axis=1)).max() < 1 / 86400
        mjd = sub["mjd"]["target"].median()
        date = Time(mjd, format="mjd")
        group = q[q.visit == visit]
        row = dict(
            visit=visit,
            mjd=mjd,
            jyear=date.jyear,
            date=date.iso[:10],
            half=1 + int(date.datetime.month >= 7),
            count=len(sub),
            used=len(sub) >= 4,
            max_offset_arcsec=group[group.label == "target"].sep.max(),
            **{name + "_frames": sum(group.label == name) for name in FIELDS},
        )
        for axis in ["east", "north"]:
            x = sub[axis]
            for label, y in [
                ("raw", x.target),
                ("corrected", x.target - 0.5 * (x.twin + x.check)),
                ("references", x.twin - x.check),
            ]:
                row[label + "_" + axis] = y.median()
                row[label + "_" + axis + "_mad"] = mad(y)
        rows.append(row)
    return pd.DataFrame(rows)


def fit(v, col):
    t = v.jyear.to_numpy() - 2019
    design = np.column_stack([np.ones(len(t)), t, v.half.to_numpy() - 1])
    val = np.linalg.lstsq(design, v[col].to_numpy(), rcond=None)[0]
    return val[1], val[2], mad(v[col].to_numpy() - design @ val)


def main():
    q = match(retrieve())
    v = visits(q)
    # Describe the mean crowding direction. This is a geometric projection only.
    axis = (
        S.loc["neighbor", ["ra", "dec"]].to_numpy(dtype=float)
        - S.loc["target", ["ra", "dec"]].to_numpy(dtype=float)
    ) * [np.cos(np.deg2rad(S.loc["target", "dec"])), 1.0]
    u = axis / np.linalg.norm(axis)
    offset = v[["corrected_east", "corrected_north"]].to_numpy()
    v["along_target_neighbor_mas"] = offset @ u
    v["perpendicular_mas"] = offset @ np.array([-u[1], u[0]])
    d = v[v.used].copy()
    results = []
    for label in ["raw", "corrected", "references"]:
        for axis in ["east", "north"]:
            key = label + "_" + axis
            slope, offset, scatter = fit(d, key)
            omit = [fit(d.drop(i), key)[0] for i in d.index]
            seasonal = {
                f"half{h}_mas_yr": np.polyfit(g.jyear, g[key], 1)[0]
                for h, g in d.groupby("half")
            }
            pm = S.loc["target", "pmra" if axis == "east" else "pmdec"]
            results.append(
                dict(
                    series=label,
                    axis=axis,
                    n=len(d),
                    residual_mas_yr=slope,
                    approximate_motion_mas_yr=pm + slope
                    if label != "references"
                    else np.nan,
                    half2_minus_half1_mas=offset,
                    scatter_mas=scatter,
                    delete_min_mas_yr=min(omit),
                    delete_max_mas_yr=max(omit),
                    **seasonal,
                )
            )
    y = pd.DataFrame(results)
    for name, val in [("motion_visits", v), ("motion_summary", y)]:
        val.to_csv(
            ROOT / (name + ".csv"),
            index=False,
            float_format="%.11g",
            lineterminator="\n",
        )
    print(y.round(2).to_string(index=False))
    print(
        v[
            [
                "date",
                "count",
                "target_frames",
                "max_offset_arcsec",
                "corrected_east",
                "corrected_north",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    print(
        "Maximum target separation",
        v.max_offset_arcsec.max(),
        "matched",
        v["count"].sum(),
    )


if __name__ == "__main__":
    main()
