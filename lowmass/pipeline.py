"""Retrospective checks using the three-band WISE pipeline and the uncertainty map."""

import hashlib

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

import atlas
from forecast import DEC, POS, RA, ROOT, get
from september import F_TARGET, NO_EXCESS, ZERO, positions


def pipeline():
    url = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
    params = {
        "catalog": "allsky_3band_p3as_psd",
        "spatial": "cone",
        "objstr": f"{RA} {DEC}",
        "radius": 25,
        "radunits": "arcsec",
        "outfmt": 1,
    }
    p = get("wdb.tbl", url, params)
    t = Table.read(p, format="ascii.ipac").to_pandas()
    cols = [
        "designation",
        "ra",
        "dec",
        "dist",
        "w1mpro",
        "w1rchi2",
        "w2mpro",
        "w2rchi2",
        "w3mpro",
        "w3sigmpro",
        "w3snr",
        "w3rchi2",
        "w3m",
        "w3nm",
        "cc_flags",
        "nb",
        "na",
        "ext_flg",
    ]
    m = t.loc[t.dist <= 3, cols].copy()
    assert len(m) == 1 and (m.w3snr >= 2).all() and m.w3sigmpro.notna().all()
    m["nominal_mJy"] = ZERO * 10 ** (-0.4 * m.w3mpro)
    m["approx_error_mJy"] = m.nominal_mJy / m.w3snr
    m["above_photospheres"] = (m.nominal_mJy - NO_EXCESS) / m.approx_error_mJy
    m["difference_from_AllWISE"] = (m.nominal_mJy - F_TARGET) / m.approx_error_mJy
    print(m.to_string(index=False))
    m.to_csv(
        ROOT / "wise_pipeline.csv",
        index=False,
        float_format="%.10g",
        lineterminator="\n",
    )
    return {
        "file": "wdb.tbl",
        "url": requests.Request("GET", url, params=params).prepare().url,
        "bytes": p.stat().st_size,
        "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
    }


def noise():
    # Match the median uncertainty within one FWHM rather than using coverage as a sensitivity proxy.
    inputs = pd.read_csv(ROOT / "wise_inputs.csv").set_index("file")
    link = inputs.loc["phase3_cov.fits", "url"].split("?")[0].replace("-cov-", "-unc-")
    p = atlas.get("phase3_unc.fits", link, {"center": POS, "size": "1360pix"})
    im, h = fits.getdata(p, header=True)
    t = positions().query("role!='calibrator'").copy()
    points = WCS(h).celestial.all_world2pix(t[["ra", "dec"]].to_numpy(), 0)
    vals = []
    for cx, cy in points:
        y, x = np.mgrid[round(cy) - 6 : round(cy) + 7, round(cx) - 6 : round(cx) + 7]
        vals.append(np.nanmedian(im[y, x][1.375 * np.hypot(y - cy, x - cx) <= 6.5]))
    t["uncertainty_DN"] = vals
    levels = t.set_index("name").uncertainty_DN
    g = (
        pd.read_csv(ROOT / "wise_summary.csv")
        .query("phase==3 and mode=='gaussian_6.5'")
        .iloc[0]
    )
    v = (
        pd.read_csv(ROOT / "wise_blanks.csv")
        .query("used and phase==3")
        .set_index("name")
    )
    ratio = levels[v.index] / levels.iloc[0]
    results = []
    for tolerance in [np.inf, 0.2, 0.1, 0.05]:
        q = v.loc[(ratio - 1).abs() <= tolerance, "gaussian_6.5_mJy"]
        assert len(q) > 0
        # The published conversion factor stays fixed. Recenter only the background.
        f = g.target_mJy - q.median()
        scatter = 1.4826 * (q - q.median()).abs().median()
        results.append(
            {
                "tolerance": "all" if not np.isfinite(tolerance) else str(tolerance),
                "target_uncertainty_DN": levels.iloc[0],
                "blank_uncertainty_DN": levels[q.index].median(),
                "n": len(q),
                "flux_mJy": f,
                "scatter_mJy": scatter,
                "above_photospheres": ((q - q.median()) >= (f - NO_EXCESS)).sum(),
                "below_AllWISE": ((q - q.median()) <= (f - F_TARGET)).sum(),
                "AllWISE_difference": (f - F_TARGET) / scatter,
            }
        )
    df = pd.DataFrame(results)
    df.to_csv(
        ROOT / "wise_local_noise.csv",
        index=False,
        float_format="%.10g",
        lineterminator="\n",
    )
    print(df.to_string(index=False))
    return atlas.LOG[-1]


if __name__ == "__main__":
    # Pipeline and map requests share the same conservative interval.
    import time

    start = time.monotonic()
    value = pipeline()
    if not (atlas.FOLDER / "phase3_unc.fits").exists():
        time.sleep(max(0, 25.5 - (time.monotonic() - start)))
    pd.DataFrame([value, noise()]).to_csv(
        ROOT / "wise_check_inputs.csv", index=False, lineterminator="\n"
    )
