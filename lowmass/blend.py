"""Independent registration for D3-D6 source separation and mock close pairs."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

from acquire import file_for
from astrometry import places, references
from extract import RATIO, field, model, profile, propagate, scene
from forecast import ROOT
from score import COLORS, mad


def fixed(h, w, sky, points, i, offset, control=None):
    """Fit the real or an artificial pair at the field-derived shift."""
    loc = points[i]
    stars = (
        points[[0, 1, 4]]
        if control is None
        else np.array([loc, loc + points[1] - points[0]])
    )
    delta = w.all_pix2world(loc + np.eye(2), 0) - sky[i]
    scale = (
        abs(np.linalg.det(np.deg2rad(delta) * [np.cos(np.deg2rad(sky[i, 1])), 1])) * 1e9
    )
    yy, xx = np.indices(h["IMAGE"].data.shape)
    sel = np.hypot(xx - loc[0], yy - loc[1]) <= 6
    xy = np.column_stack([xx[sel], yy[sel]])
    z = h["IMAGE"].data[sel].astype(float) * scale
    v = h["VARIANCE"].data[sel].astype(float) * scale**2
    mask = h["FLAGS"].data[sel].astype(np.int64)
    keep = np.isfinite(z + v) & (v > 0) & ((mask & ~(1 << 21)) == 0)
    xy, z, sigma = xy[keep], z[keep], np.sqrt(v[keep])
    psf, cell = profile(h, loc)
    if control is not None:
        s = np.array([control["dx"], control["dy"]])
        companion = control["total"] * RATIO.neighbor / RATIO.target
        z += companion * model(xy, stars[1] + s, psf)
    f, _, _, a, rms, _ = scene(xy, stars, psf, z, sigma, shift=offset)
    core = a[:, :2].sum(axis=0).min()
    if core < 0.85 and control is not None:
        return None
    return {
        "main": f[0],
        "neighbor": f[1],
        "fraction": f[1] / f[:2].sum(),
        "core": core,
        "rms": rms,
        "dx": offset[0],
        "dy": offset[1],
        "cell": cell,
    }


def pairs(key, refs):
    with fits.open(file_for(key)) as h:
        hdr = h["IMAGE"].header
        t = Time(hdr["MJD-AVG"], format="mjd", scale="utc")
        w = WCS(hdr, h).celestial
        sky = np.vstack([propagate(t), places(refs, t)])
        points = w.all_world2pix(sky, 0)
        wave = WCS(hdr, h, key="W").wcs_pix2world(points, 0)
        ok = {}
        for i in range(5, len(points)):
            q = field(h, w, sky, points, wave, i)
            if q["accepted"]:
                ok[i] = q
        result = {}
        for i in [0, *ok]:
            shifts = [[v["dx"], v["dy"]] for j, v in ok.items() if j != i]
            if len(shifts) < 5:
                continue
            val = fixed(h, w, sky, points, i, np.median(shifts, axis=0), ok.get(i))
            if val is None:
                continue
            val["n_ref"] = len(shifts)
            label = "pair" if i == 0 else refs.source_id.iloc[i - 5]
            result[label] = val
        return result


def estimate(row, refs, phot):
    measures = {det: pairs(getattr(row, f"key_{det}"), refs) for det in [3, 6]}
    common = sorted(set(measures[3]) & set(measures[6]))
    if "pair" not in common:
        return [], []
    changes = []
    for label in common:
        group = {det: measures[det][label] for det in measures}
        changes.append(
            dict(
                release=row.release,
                key=row.key_6,
                source=label,
                delta=group[6]["fraction"] - group[3]["fraction"],
                **{
                    f"{name}_{det}": x
                    for det in group
                    for name, x in group[det].items()
                },
            )
        )
    colors = []
    fit = {j: measures[j]["pair"] for j in [3, 6]}
    for ref in ["twin", "check"]:
        if not getattr(row, "use_" + ref):
            continue
        color = {}
        for det in [3, 6]:
            t = phot.loc[getattr(row, f"key_{det}")]
            color[det] = t[ref + "_total"] * (t[ref + "_wave"] / t.pair_wave) ** 2
        scale = color[6] / color[3]
        extra = {tag: fit[6][tag] - scale * fit[3][tag] for tag in ["main", "neighbor"]}
        f3 = fit[3]["fraction"]
        relative = sum(extra.values()) / (fit[6]["main"] + fit[6]["neighbor"])
        # Retrospective broad-band proxy only. Map Ks to D3 and W2 to D6.
        gcns = COLORS.query("model=='gaia' and band==2").set_index("label")["median"]
        k_n = 10 ** (0.4 * (gcns.neighbor - gcns[ref]))
        k_t = 10 ** (0.4 * (gcns.target - gcns[ref]))
        corrected = f3 * k_n / (f3 * k_n + (1 - f3) * k_t)
        colors.append(
            {
                "release": row.release,
                "key": row.key_6,
                "ref": ref,
                "scale": scale,
                "main": extra["main"],
                "neighbor": extra["neighbor"],
                "total": sum(extra.values()),
                "free_total": getattr(row, ref + "_total_extra"),
                "fraction_change": fit[6]["fraction"] - f3,
                "predict_main_only": -relative * f3,
                "predict_neighbor_only": relative * (1 - f3),
                "gcns_photospheres": corrected - f3,
                "gcns_main_only": (1 - relative) * f3 * k_n - f3,
                "gcns_neighbor_only": 1 - (1 - relative) * (1 - f3) * k_t - f3,
            }
        )
    return changes, colors


def main():
    s = pd.read_csv(ROOT / "simultaneous.csv").query("use_twin")
    phot = pd.concat(
        [pd.read_csv(ROOT / v) for v in ("photometry.csv", "d3_photometry.csv")]
    ).set_index("key")
    refs = references()
    assert (
        refs.source_id.tolist()
        == pd.read_csv(
            ROOT / "registration_stars.csv", dtype={"source_id": str}
        ).source_id.tolist()
    )
    changes = []
    colors = []
    for row in s.itertuples():
        a, b = estimate(row, refs, phot)
        changes += a
        colors += b
    c = pd.DataFrame(colors)
    v = pd.DataFrame(changes)
    fields = [
        "main",
        "neighbor",
        "total",
        "free_total",
        "fraction_change",
        "predict_main_only",
        "predict_neighbor_only",
        "gcns_photospheres",
        "gcns_main_only",
        "gcns_neighbor_only",
    ]
    summary = []
    q = (
        v.groupby(["release", "source"])
        .delta.agg(n="size", median="median", scatter=mad)
        .reset_index()
    )
    q["use"] = q.n >= 3
    for (rel, ref), g in c.groupby(["release", "ref"]):
        z = q[(q.release == rel) & (q.source != "pair") & q.use]["median"]
        summary.append(
            dict(
                release=rel,
                ref=ref,
                n=len(g),
                **{k: g[k].median() for k in fields},
                **{
                    k + "_mad": mad(g[k])
                    for k in ["main", "neighbor", "total", "fraction_change"]
                },
                n_controls=len(z),
                control_min=z.min(),
                control_max=z.max(),
                control_offset=z.median(),
                control_scatter=mad(z),
            )
        )
    y = pd.DataFrame(summary)
    for name, t in [
        ("blend_checks", q),
        ("blend_placements", v),
        ("blend_colors", c),
        ("blend_summary", y),
    ]:
        t.to_csv(
            ROOT / (name + ".csv"),
            index=False,
            float_format="%.10g",
            lineterminator="\n",
        )
    print(y.round(4).to_string(index=False))
    print(q.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
