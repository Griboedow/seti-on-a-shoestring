"""Exploratory additive injection at independent WCS centers and header zero points.

Generate the perturbation with a piecewise-constant PSF grid, recover with the
primary bilinear PSF. Keep all data, masks and empirical gains unchanged.
"""

import numpy as np
import pandas as pd
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from analyze import fit, scans
from extract import detector, fit_cutout, grid, local_model, psf
from prepare import ROOT, TARGET, field
from shared import F0, INJECT, MEANS, PK, XX, YY, apparent, save


def main():
    cat = field()
    phot = pd.read_csv(ROOT / "photometry.csv").query("method=='primary'").copy()
    f = pd.read_csv(ROOT / "frames.csv")
    inputs = cat.set_index("designation").index
    additive = []
    extra = []
    for r in f.itertuples():
        sky = cat[["ra", "dec"]].to_numpy().copy()
        sky[inputs == TARGET] = apparent(r.mjd)
        for b in (1, 2):
            data, mask, h = detector(r, b)
            xy = WCS(h).all_world2pix(sky, 0, quiet=True)
            index = cKDTree(xy)
            measured = (cat[f"w{b}sigmpro"] > 0).values
            frac = INJECT[r.run, b] * np.cos(2 * np.pi * (r.phase - PK[r.run]))
            q = phot[
                (phot.band == b)
                & phot.scan_id.eq(r.scan_id)
                & phot.frame_num.eq(r.frame_num)
            ]
            for star in q.itertuples():
                j = inputs.get_loc(star.designation)
                x, y = xy[j]
                assert np.hypot(x - star.x, y - star.y) < 1.0e-6
                near = [
                    k
                    for k in index.query_ball_point(xy[j], 9.0)
                    if k != j and measured[k]
                ]
                # The input waveform uses only static source fluxes. No measured
                # shift, target flux or empirical gain sets the injected counts.
                base = (
                    MEANS[r.run, b]
                    if star.designation == TARGET
                    else F0[b] * 10 ** (-0.4 * star.mag)
                )
                dn = base * frac * 10 ** (0.4 * h["MAGZP"]) / F0[b]
                ix, iy = (
                    np.floor(9 * (xy[j] + 0.5) / np.array(data.shape)[::-1])
                    .astype(int)
                    .clip(0, 8)
                )
                source = grid(b)[iy, ix].astype(float)
                fitted = local_model(grid(b), x, y, data.shape)
                if star.designation == TARGET:
                    # Include the 27-arcsec star just outside the original
                    # neighbor list. Only a section of its halo is in the fit.
                    wider = [
                        k
                        for k in index.query_ball_point(xy[j], 10.5)
                        if k != j and measured[k]
                    ]
                    wider.sort(key=lambda k: -np.linalg.norm(xy[k] - xy[j]))
                    wide = fit_cutout(
                        data, mask, fitted, x, y, xy[wider] - xy[j], 2.0, None
                    )
                    extra.append(
                        {
                            "index": star.Index,
                            "flux": wide["raw"] / star.conversion,
                            "n": wide["n_other"],
                            "neighbor_ratio": wide["neighbor_ratio"],
                            "rms": wide["residual_rms"],
                        }
                    )
                xx, yy = XX + round(x), YY + round(y)
                keep = (
                    (xx >= 0) & (xx < data.shape[1]) & (yy >= 0) & (yy < data.shape[0])
                )
                u, v = xx[keep], yy[keep]
                original = data[v, u].copy()
                data[v, u] = original + dn * psf(source, u - x, v - y)
                calc = fit_cutout(data, mask, fitted, x, y, xy[near] - xy[j], 2.0, None)
                data[v, u] = original
                additive.append(
                    {"index": star.Index, "added": calc["raw"] / star.conversion}
                )
    wider = pd.DataFrame(extra).set_index("index")
    ext = phot.loc[wider.index].copy()
    ext["flux"] = wider.flux
    ext["flux_added"] = wider.flux
    wide_fits = pd.DataFrame([fit(g) for _, g in scans(ext).groupby(["run", "band"])])
    wide_fits["signed_mJy"] = [
        r.cosine * MEANS[r.run, r.band] for r in wide_fits.itertuples()
    ]
    keep = ["run", "band", "n", "cosine", "cosine_err", "sine", "signed_mJy"]
    report = wide_fits[keep].copy()
    report["distant_neighbor_ratio"] = (
        wider.groupby([ext.run, ext.band]).neighbor_ratio.median().values
    )
    save(report, "wide_neighbors.csv")
    print("Expanded neighbor test", report.round(4).to_string(index=False), sep="\n")
    s = pd.DataFrame(additive).set_index("index")
    assert len(s) == len(phot) and s.index.is_unique
    phot["flux_added"] = s.added.reindex(phot.index).to_numpy()
    t = scans(phot)
    a = pd.DataFrame([fit(g) for _, g in t.groupby(["run", "band", "designation"])])
    a = a[a.usable]
    a = a[
        [
            "run",
            "band",
            "designation",
            "mag",
            "n",
            "close",
            "cosine",
            "injected_total",
            "response",
        ]
    ]
    save(a, "additive.csv")
    for (run, b), g in a.groupby(["run", "band"]):
        c = g[g.designation != TARGET]
        target = g[g.designation == TARGET].iloc[0]
        print(
            run,
            b,
            len(c),
            "change divided by input, target and control median/range",
            round(target.response, 3),
            np.round([c.response.median(), c.response.min(), c.response.max()], 3),
            "above target",
            (c.injected_total > target.cosine).sum(),
        )


if __name__ == "__main__":
    main()
