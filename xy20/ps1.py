"""Audit short-exposure Pan-STARRS1 matches, including one Gaia blend."""

import sys
import time
import warnings

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter

from plates import at_observation, centroid, stamp
from vectors import ROOT, SCRATCH, load_raw

CUT = "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi"
# Conventional survey products found in SSOIS, with one skycell per epoch.
CELLS = {
    "56590_61351": "1251.098.z",
    "56597_59316": "1342.014.r",
    "56597_59437": "1342.014.r",
    "56597_60617": "1342.014.r",
    "56613_49560": "1435.001.y",
    "56621_56303": "1527.007.i",
    "56621_57412": "1527.007.i",
    "56622_59277": "1527.024.r",
    "56622_59337": "1527.024.r",
    "56622_60359": "1527.024.r",
    "56733_46653": "2045.078.i",
    "56733_47868": "2045.078.i",
    "56733_49079": "2045.078.i",
    "56733_50287": "2045.078.i",
}


def manifest():
    df = pd.read_csv(SCRATCH / "ssos.tsv", sep="\t")
    entries = []
    for epoch, code in CELLS.items():
        field, sub, filt = code.split(".")
        filename = f"rings.v3.skycell.{field}.{sub}.wrp.{filt}.{epoch}"
        item = df[df.Image == filename].iloc[0]
        jd = Time(float(item.MJD), format="mjd", scale="tai").utc.jd
        entries.append(
            {
                "epoch": epoch,
                "remote": f"/rings.v3.skycell/{field}/{sub}/{filename}.fits",
                "jd": jd,
            }
        )
    tl = " ".join(f"{r['jd']:.9f}" for r in entries)
    rows = load_raw(
        "ps1_sample",
        COMMAND="'2013 XY20;'",
        EPHEM_TYPE="OBSERVER",
        CENTER="'F51@399'",
        TLIST="'" + tl + "'",
        QUANTITIES="'1,3,9,20,37'",
        ANG_FORMAT="DEG",
        TIME_DIGITS="FRACSEC",
        EXTRA_PREC="YES",
        CAL_FORMAT="JD",
    )
    for item, line in zip(entries, rows, strict=True):
        assert abs(float(line[0]) - item["jd"]) < 1e-8
        item.update(ra_obs=float(line[3]), dec_obs=float(line[4]), vmag=float(line[7]))
    pd.DataFrame(entries).to_csv(ROOT / "ps1_images.csv", index=False)


def get_cutout(r):
    path = SCRATCH / f"warp_{r.epoch}.fits"
    if not path.exists():
        p = {
            "ra": r.ra_obs,
            "dec": r.dec_obs,
            "red": r.remote,
            "size": 151,
            "format": "fits",
        }
        response = requests.get(CUT, params=p, timeout=70)
        response.raise_for_status()
        assert response.content[:6] == b"SIMPLE"
        path.write_bytes(response.content)
        time.sleep(1.0)
    return path


def blend(r, w, im, x, y):
    p = SCRATCH / "gaia_blend.resp"
    if not p.exists():
        params = {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": "SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',94.647619,4.168298,0.002))",
        }
        resp = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync", params=params, timeout=60
        )
        resp.raise_for_status()
        p.write_bytes(resp.content)
    stars = pd.read_csv(p, dtype={"source_id": str})
    a, b = at_observation(stars, r.jd)
    fit = centroid(im, x, y)
    ra, dec = w.all_pix2world([[fit["x"], fit["y"]]], 0)[0]

    def distance(u, v):
        return 3600 * np.hypot((u - ra) * np.cos(np.deg2rad(dec)), v - dec)

    star = distance(a, b).argmin()
    return {
        "gaia_source": stars.source_id.iloc[star],
        "star_g": stars.phot_g_mean_mag.iloc[star],
        "fit_to_star": distance(a, b)[star],
        "fit_to_xy20": distance(r.ra_obs, r.dec_obs),
    }


def run():
    if "--refresh" in sys.argv:
        manifest()
    entries = []
    for r in pd.read_csv(ROOT / "ps1_images.csv", dtype={"epoch": str}).itertuples():
        with fits.open(get_cutout(r)) as h:
            hdr = h[0].header
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", FITSFixedWarning)
                w = WCS(hdr)
            jd = Time(
                hdr["MJD-OBS"] + hdr["EXPTIME"] / 2 / 86400,
                format="mjd",
                scale=hdr["TIMESYS"].lower(),
            ).utc.jd
            assert abs(jd - r.jd) * 86400 < 0.1
            im = h[0].data.astype(float)
            x, y = w.all_world2pix([[r.ra_obs, r.dec_obs]], 0)[0]
            cut = stamp(im, x, y, 45)
            valid = np.isfinite(cut)
            result = {
                "epoch": r.epoch,
                "utc": Time(jd, format="jd").iso,
                "valid_of_81": valid[41:50, 41:50].sum(),
            }
            if valid[45, 45]:
                smooth = gaussian_filter(
                    np.nan_to_num(cut - np.nanmedian(cut), nan=0), 2
                )
                vals = smooth[valid]
                result["center_contrast"] = (smooth[45, 45] - np.median(vals)) / (
                    1.4826 * np.median(abs(vals - np.median(vals)))
                )
            if r.epoch == "56613_49560":
                result.update(blend(r, w, im, x, y))
            entries.append(result)
    a = pd.DataFrame(entries)
    a.to_csv(ROOT / "ps1_screen.csv", index=False)
    print(a.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
