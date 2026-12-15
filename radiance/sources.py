"""Archive retrieval, binary geometry, empirical comparisons and detector units."""

import hashlib
import time
import xml.etree.ElementTree as ET
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.constants import GM_sun, L_sun, R_sun, au, pc, sigma_sb
from astropy.io import fits
from scipy.interpolate import RectBivariateSpline, RegularGridInterpolator
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
GM = GM_sun.value
RS = R_sun.value
LS = L_sun.value
AU = au.value
PC = pc.value
SIG = sigma_sb.value
HOST = 1005873614080407296
F0 = np.array([666700.0, 309540.0, 171787.0, 31674.0, 8363.0])
DMAG = np.log(10) / 2.5
SCORE = REPO / "shortwave/hosts/scores.csv"
WAVES = ["Ks", "W1", "W2", "W3", "W4"]
MASS = 0.80356235266
INEP = (
    pd.read_csv(REPO / "epoch/fits.csv")
    .query("mode=='joint' and band=='rv' and not elliptic")
    .iloc[0]
)
DIST = 1000.0 / 61.278450409
WISE = "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/"
DA = "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_DA"
QUARLES = "https://raw.githubusercontent.com/saturnaxis/CBP_stability/cfc30980a0189a082b8ee0f244c388aeb6f789de/"
URLS = {
    "a_crit.txt": QUARLES + "a_crit.txt",
    "Table_DA": DA,
    "vega.fits": "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits",
    "sec6_4a.tbl3.html": "https://irsa.ipac.caltech.edu/data/2MASS/docs/releases/allsky/doc/sec6_4a.tbl3.html",
    "Ks.xml": "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks",
    **{f"RSR-W{j}.txt": WISE + f"RSR-W{j}.txt" for j in range(1, 5)},
}


def save(frame, name, precision="%.13g"):
    comp = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
    frame.to_csv(
        ROOT / name,
        index=False,
        lineterminator="\n",
        float_format=precision,
        compression=comp,
    )


def retrieve():
    old = (
        pd.read_csv(ROOT / "inputs.csv").set_index("name")
        if (ROOT / "inputs.csv").exists()
        else None
    )
    rows = []
    for name, url in URLS.items():
        dest = SCR / name
        for location in [
            "ring/cache",
            "infrared/data",
            "tides/scratch",
            "photocentre/scratch",
        ]:
            other = REPO / location / name
            if not dest.exists() and other.exists():
                dest.write_bytes(other.read_bytes())
        if not dest.exists():
            for pause in [0, 20, 60]:
                time.sleep(pause)
                try:
                    r = requests.get(url, timeout=(20, 90))
                    r.raise_for_status()
                    assert len(r.content) > (
                        1500 if name == "sec6_4a.tbl3.html" else 4000
                    )
                    dest.write_bytes(r.content)
                    break
                except requests.RequestException:
                    if pause == 60:
                        raise
            time.sleep(2.0)
        payload = dest.read_bytes()
        if name == "sec6_4a.tbl3.html":
            # Use only the numerical table. Surrounding web layout may change.
            payload = payload.split(b"<pre>")[1].split(b"</pre>")[0]
            payload = b" ".join(payload.split())
        digest = hashlib.sha256(payload).hexdigest()
        if old is not None:
            assert digest == old.at[name, "sha256"], "Check archive version for " + name
        rows.append({"name": name, "url": url, "sha256": digest, "bytes": len(payload)})
    save(pd.DataFrame(rows), "inputs.csv")


@cache
def response(j, stretch=1.0, legacy_ks=False):
    if j == 0:
        xml = ET.parse(SCR / "Ks.xml")
        assert xml.find('.//{*}PARAM[@name="DetectorType"]').attrib["value"] == "1"
        alt_wave, alt_trans = np.array(
            [[float(e.text) for e in row] for row in xml.findall(".//{*}TR")]
        ).T
        irsa = (
            (SCR / "sec6_4a.tbl3.html")
            .read_bytes()
            .split(b"<pre>")[1]
            .split(b"</pre>")[0]
        )
        wave, trans = np.loadtxt(irsa.splitlines()).T
        wave *= 10000.0
        np.testing.assert_allclose(alt_wave, wave, atol=1.0e-6)
        np.testing.assert_allclose(alt_trans, trans, atol=5.0e-5)
        if legacy_ks:
            wave, trans = alt_wave, alt_trans
    else:
        wave, trans = np.loadtxt(SCR / f"RSR-W{j}.txt", usecols=(0, 1)).T
        wave *= 10000.0 * (stretch if j == 4 else 1.0)
    with fits.open(SCR / "vega.fits", memmap=False) as ff:
        data = ff[1].data
        # CALSPEC to W m^-2 m^-1. Count photons using the tabulated responses.
        vega = np.interp(wave, data["WAVELENGTH"], data["FLUX"]) * 1.0e7
    x = wave * 1.0e-10
    # IRSA 2MASS RSRs already incorporate the wavelength factor.
    # The WISE RSR-W files specify QE per incident photon.
    q = trans * x if j != 0 or legacy_ks else trans
    assert np.all(q >= 0.0) and np.all(np.diff(x) > 0)
    return x, q / np.trapezoid(vega * q, x) * F0[j]


@cache
def stars():
    table = pd.read_csv(SCORE)
    target = table[table.id == HOST].iloc[0]
    controls = table[
        (table.id != HOST)
        & table.primary
        & (table.w2mpro > 7)
        & (table.w2sigmpro < 0.06)
    ]
    return target, controls


def templates():
    star, pool = stars()
    result = []
    for key in ["bp_rp", "MG", "GK"]:
        sub = pool.iloc[np.argsort(abs(pool[key] - star[key]).to_numpy())[:35]]
        bands = [f"w{j}mpro" for j in range(1, 5)]
        colors = sub.Ksmag.to_numpy()[:, None] - sub[bands].to_numpy()
        if key == "bp_rp":
            for ident, c in zip(sub.id, colors, strict=True):
                result.append([str(ident), *c])
        result.append(["median_" + key, *np.nanmedian(colors, axis=0)])
    df = pd.DataFrame(result, columns=["template", "K_W1", "K_W2", "K_W3", "K_W4"])
    assert np.isfinite(df[["K_W2", "K_W3", "K_W4"]]).all().all()
    return df


def ratios(row):
    color = np.array([0.0, *row[["K_W1", "K_W2", "K_W3", "K_W4"]].to_numpy(float)])
    return F0 / F0[0] * np.exp(DMAG * color)


@cache
def secondary(mass=MASS):
    seq = pd.read_csv(REPO / "photocentre/atmosphere.csv").sort_values("mass")
    g = np.interp(mass, seq.mass, seq.log_g)
    temp = np.interp(mass, seq.mass, seq.temp_K)
    radius = np.sqrt(GM * mass / 10 ** (g - 2))
    names = (
        (SCR / "Table_DA").read_text().splitlines()[1].replace("log g", "log_g").split()
    )
    data = np.loadtxt(SCR / "Table_DA", skiprows=2)
    ga, te = np.unique(data[:, 1]), np.unique(data[:, 0])
    mags = []
    for k in WAVES:
        f = RectBivariateSpline(
            ga, te, data[:, names.index(k)].reshape(len(ga), len(te))
        )
        mags.append(f(g, temp).item())
    flux = F0 * np.exp(-DMAG * np.array(mags)) * (10.0 / DIST) ** 2
    lum = 4 * np.pi * SIG * radius**2 * temp**4
    return temp, radius, lum, flux


@cache
def geometric(mass=MASS, e=0.0063):
    grid = (
        pd.read_csv(SCR / "a_crit.txt")
        .drop_duplicates()
        .pivot(index="#mu", columns="eb", values="a_crit")
    )
    limit = RegularGridInterpolator(
        (grid.index.to_numpy(), grid.columns.to_numpy()), grid.to_numpy()
    )
    sep = (GM * (0.27 + mass) * (INEP.period * 86400 / (2 * np.pi)) ** 2) ** (
        1 / 3
    ) / AU
    mu = 0.27 / (mass + 0.27)
    edge = sep * limit((mu, e)).item()
    t, r, l, _ = secondary(mass)
    return {
        "mass": mass,
        "e": e,
        "sep_au": sep,
        "am_au": sep * (1 - mu),
        "aw_au": sep * mu,
        "edge_au": edge,
        "wd_temp": t,
        "wd_radius_solar": r / RS,
        "wd_lum": l,
        "red_lum": 0.008 * LS,
        "lum": l + 0.008 * LS,
    }


def hottest(r, faces=4, mass=MASS, e=0.0063):
    # Circular geometry for heating. The incident flux is convex in the
    # cosine of azimuth. Its maximum occurs at one of the two ends.
    b = geometric(mass, e)
    x = np.asarray(r)
    assert np.all(x > b["am_au"])
    power = np.maximum.reduce(
        [
            b["red_lum"] / (x - s * b["am_au"]) ** 2
            + b["wd_lum"] / (x + s * b["aw_au"]) ** 2
            for s in (-1.0, 1.0)
        ]
    )
    return (power / (4 * np.pi * SIG * AU**2 * faces)) ** 0.25


def hot_distance(temp, faces=4, mass=MASS):
    b = geometric(mass)
    return brentq(lambda r: hottest(r, faces, mass) - temp, b["am_au"] + 1.0e-7, 1.0e5)


if __name__ == "__main__":
    retrieve()
    d = templates()
    save(d, "templates.csv")
    print(d.tail(3))
    rows = []
    for m in [0.64, 0.747, MASS, 0.902, 1.03]:
        for e in [0.0, 0.0063]:
            out = geometric(m, e).copy()
            for f in [1, 2, 4]:
                out["T" + str(f)] = hottest(out["edge_au"], f, m, e)
            rows.append(out)
    save(pd.DataFrame(rows), "orbits.csv")
    print(pd.DataFrame(rows).round(5).to_string(index=False))
    print("WD mJy", secondary()[-1])
