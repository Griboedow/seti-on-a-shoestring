"""Archive inventory and fixed thermal predictions before opening spectral images."""

import csv
import hashlib
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.table import Table

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
RA, DEC = 78.89026696, -17.91013761
POS = f"{RA:.8f},{DEC:.8f}"
SIA = "https://irsa.ipac.caltech.edu/SIA"
STARS = {
    "target": "2981818948336660224",
    "neighbor": "2981819017056137088",
    "twin": "2981817264709476352",
    "check": "2981820322726195456",
}
TEMPS = [0.0, 301.7, 346.4, 400.0, 450.0, 500.0]
NORM_W3 = (1.0 - 1.0 / 4.65) * 10 ** (-0.4 * 9.050)


def get(name, base, params=None):
    p = SCR / name
    if not p.exists():
        r = requests.get(base, params=params, timeout=(15, 120))
        r.raise_for_status()
        assert r.content[:1] != b"<" and len(r.content) <= 30000000
        p.write_bytes(r.content)
        time.sleep(4)
    return p


def catalogs():
    q = f"select source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,phot_variable_flag,radial_velocity,teff_gspphot from gaiadr3.gaia_source where contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DEC},0.25))=1 and phot_g_mean_mag<19"
    g = pd.read_csv(
        get(
            "field_gaia.csv",
            "https://gea.esac.esa.int/tap-server/tap/sync",
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        ),
        dtype={"source_id": str},
    )
    d = {}
    for name in ["fp_psc", "allwise_p3as_psd"]:
        p = get(
            "field_" + name + ".tbl",
            "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",
            {
                "catalog": name,
                "spatial": "cone",
                "objstr": f"{RA} {DEC}",
                "radius": 875,
                "radunits": "arcsec",
                "outfmt": 1,
            },
        )
        d[name] = Table.read(p, format="ascii.ipac").to_pandas()
    result = []
    near = []
    for name, id_ in STARS.items():
        row = g[g.source_id == id_].iloc[0].to_dict()
        row["label"] = name
        for cat, v in d.items():
            r = (
                np.hypot(
                    (v.ra - row["ra"]) * np.cos(np.deg2rad(DEC)), v.dec - row["dec"]
                )
                * 3600
            )
            obj = v.loc[r.idxmin()]
            assert r.min() < 1.0
            row[cat] = obj.designation
            cols = (
                ["j_m", "j_msigcom", "h_m", "k_m", "k_msigcom"]
                if cat == "fp_psc"
                else ["w1mpro", "w2mpro", "w3mpro", "w4mpro", "ph_qual", "cc_flags"]
            )
            row.update({s: obj[s] for s in cols})
            if cat == "allwise_p3as_psd":
                for a in v[(r > 10) & (r < 33) & (v.w1mpro < 16)].itertuples():
                    near.append(
                        {
                            "label": name,
                            "designation": a.designation,
                            "ra": a.ra,
                            "dec": a.dec,
                            "w1mag": a.w1mpro,
                        }
                    )
        row["MK"] = row["k_m"] + 5 * np.log10(row["parallax"]) - 10
        result.append(row)
    pd.DataFrame(result).to_csv(ROOT / "stars.csv", index=False, float_format="%.14g")
    pd.DataFrame(near, columns=["label", "designation", "ra", "dec", "w1mag"]).to_csv(
        ROOT / "background.csv", index=False
    )
    return pd.DataFrame(result).set_index("label")


def archive():
    frames = []
    for rel in ["spitzer_sha", "spitzer_seip", "spherex_dr1", "spherex_qr3"]:
        p = get(
            rel + ".csv",
            SIA,
            {
                "COLLECTION": rel,
                "POS": f"CIRCLE {RA} {DEC} 0.00015",
                "RESPONSEFORMAT": "csv",
            },
        )
        recs = list(csv.DictReader(p.open(encoding="utf-8")))
        print(rel, len(recs))
        if not rel.startswith("spherex"):
            continue
        for z in recs:
            det = int(z["energy_bandpassname"][-1])
            relname = rel.split("_")[-1]
            link = z["access_url"]
            assert link.startswith(
                "https://irsa.ipac.caltech.edu/ibe/data/spherex/" + relname + "/level2/"
            )
            if det >= 4:
                frames.append(
                    {
                        "release": relname,
                        "det": det,
                        "mjd": float(z["t_min"]),
                        "obs_id": z["obs_id"],
                        "url": link,
                    }
                )
    v = (
        pd.DataFrame(frames)
        .sort_values(["release", "det", "mjd"])
        .drop_duplicates(["obs_id", "det"])
    )
    # Complete D5 and D6 coverage, 12 D4 images per release for the blue check.
    groups = []
    for (_, det), g in v.groupby(["release", "det"]):
        if det == 4:
            g = g.iloc[np.rint(np.linspace(0, len(g) - 1, 12)).astype(int)]
        groups.append(g)
    y = pd.concat(groups).sort_values(["release", "mjd", "det"]).reset_index(drop=True)
    y["key"] = [f"spx{i:03d}" for i in range(len(y))]
    y.to_csv(ROOT / "selection.csv", index=False)
    print(y.groupby(["release", "det"]).size())


def calibration():
    items = []
    for name, url, sha in [
        (
            "RSR-W3.txt",
            "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/RSR-W3.txt",
            "8b22f32cc64d82aaf2fa3e7360cea220fc808c62823c5220b6c88b46c74bdb8b",
        ),
        (
            "alpha_lyr_stis_011.fits",
            "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits",
            "60aebf5c193223f69061cd176d6309730c3210051fffad0dd6ad44475199ceaa",
        ),
    ]:
        p = ROOT.parent / "companion" / "data" / name
        if not p.exists():
            p = get(name, url)
        assert hashlib.sha256(p.read_bytes()).hexdigest() == sha
        items.append(p)
    w, r, _ = np.loadtxt(items[0]).T
    v = fits.getdata(items[1], 1)
    f = np.interp(
        w,
        v["WAVELENGTH"] * 1.0e-4,
        v["FLUX"] * v["WAVELENGTH"] ** 2 / 2.99792458e18 * 1.0e26,
    )
    return w, r / w, NORM_W3 * np.trapezoid(f * r / w, w)


def blackbody(x, temp):
    return np.asarray(x, dtype=float) ** -3 / np.expm1(14387.76877 / (x * temp))


def trend(wave, temp, cal):
    if temp == 0:
        return np.zeros_like(wave, dtype=float)
    w, response, norm = cal
    return norm * blackbody(wave, temp) / np.trapezoid(blackbody(w, temp) * response, w)


def predict():
    cal = calibration()
    rows = []
    for t in TEMPS:
        for lo, hi in [(3.10, 3.75), (3.90, 4.35), (4.45, 4.98), (4.75, 4.98)]:
            f = trend(np.linspace(lo, hi, 501), t, cal)
            rows.append(
                {
                    "K": t,
                    "lo_micron": lo,
                    "hi_micron": hi,
                    "minimum_mJy": f.min(),
                    "median_mJy": np.median(f),
                    "maximum_mJy": f.max(),
                }
            )
    pd.DataFrame(rows).to_csv(
        ROOT / "predictions.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    catalogs()
    archive()
    predict()
