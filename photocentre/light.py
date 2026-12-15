"""Synthetic Gaia light ratios for a DA companion and angular photocentre scale."""
import hashlib
import csv
import numpy as np
from scipy.interpolate import RectBivariateSpline
import requests

from epochs import ROOT, SCR, TARGET, MF, A_SIN, M1

GRID_URL = "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_DA"
GRID_HASH = "85017c5d59255aa81d378b7e7ad32b8c3345bc07b3e01a5ced4dadcc97fa342b"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SCR.mkdir(exist_ok=True, parents=True)


def inputs():
    path = SCR / "Table_DA"
    if not path.exists():
        r = requests.get(GRID_URL, timeout=(15, 60))
        r.raise_for_status()
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == GRID_HASH
    for release in ("gaiadr3", "gaiadr4"):
        path = SCR / (release + ".csv")
        if not path.exists():
            query = ("SELECT source_id,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag "
                     f"FROM {release}.gaia_source WHERE source_id={TARGET}")
            r = requests.get(TAP, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                             timeout=(15, 60))
            r.raise_for_status()
            assert r.text.startswith("source_id")
            path.write_bytes(r.content)


def system_mags(release="gaiadr3"):
    with (SCR / (release + ".csv")).open(encoding="utf-8-sig") as src:
        data = list(csv.DictReader(src))
    assert len(data) == 1 and int(data[0]["source_id"]) == TARGET
    return np.array([float(data[0][f"phot_{band}_mean_mag"]) for band in ("g", "bp", "rp")])


class DA:
    def __init__(self, temperature=None, shift=0., degree=3):
        path = SCR / "Table_DA"
        fields = path.read_text().splitlines()[1].replace("log g", "log_g").split()
        grid = np.loadtxt(path, skiprows=2)
        g, t = np.unique(grid[:, 1]), np.unique(grid[:, 0])
        assert np.all(grid[:, 1].reshape(len(g), -1) == g[:, None])
        assert np.all(grid[:, 0].reshape(len(g), -1) == t[None, :])
        # These are coupled fits, not independent distributions for mass and temperature.
        self.gravity = np.linspace(7.5, 9.0, 3001)
        self.temp = np.interp(self.gravity, [7.87, 8., 8.80], [6200., 6300., 7200.])
        if temperature is not None:
            self.temp[:] = temperature
        self.temp += shift
        self.tables = {}
        for name in ("M/Mo", "G3", "G3_BP", "G3_RP", "Ks"):
            model = RectBivariateSpline(g, t, grid[:, fields.index(name)].reshape(len(g), -1),
                                        kx=degree, ky=degree)
            self.tables[name] = model(self.gravity, self.temp, grid=False)
        self.mass = self.tables["M/Mo"]
        assert np.all(np.diff(self.mass) > 0)
        self.total = system_mags()

    def details(self, mass, parallax):
        vals = [np.interp(mass, self.mass, self.tables[band]) for band in ("G3", "G3_BP", "G3_RP", "Ks")]
        beta = 10.**(.4*(self.total - vals[:3])) * (parallax/100.)**2
        return dict(mass=mass, log_g=np.interp(mass, self.mass, self.gravity),
                    temp_K=np.interp(mass, self.mass, self.temp), abs_G=vals[0], abs_BP=vals[1],
                    abs_RP=vals[2], abs_Ks=vals[3], G_fraction=beta[0], BP_fraction=beta[1],
                    RP_fraction=beta[2], shrinkage=1-beta[0]*(1+M1/mass))

    def beta(self, mass, parallax):
        g = np.interp(mass, self.mass, self.tables["G3"])
        return 10.**(.4*(self.total[0]-g)) * (parallax / 100.)**2


def physical(mass, angle, parallax, sense, da, primary=M1, rv=1., beta=None, beta_scale=1.):
    # The same RV semi-amplitude sets the projected length and the mass function.
    sini = np.cbrt(MF * (primary+mass)**2) * rv / mass
    if beta is None:
        beta = da.beta(mass, parallax) * beta_scale
    dilution = 1 - beta * (primary + mass) / mass
    major = A_SIN * rv * parallax * dilution / sini
    minor = sense * major * np.sqrt(1 - sini*sini)
    c, s = np.cos(angle), np.sin(angle)
    return np.array([major*c, major*s, -minor*s, minor*c]), beta, np.rad2deg(np.arcsin(sini))
