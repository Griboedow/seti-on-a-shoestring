"""Linearize the orbit at JPL solution #25 and export a small offline design matrix."""

import csv

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from vectors import ROOT, get_vectors, load_raw

AU = 149597870.700
DAY = 86400.0
C = 299792.458
RAD = 180 / np.pi * 3600
EPOCH = 2457720.5
GM = {
    "sun": 132712440041.2794,
    "earth": 398600.435507,
    "moon": 4902.800118,
    "mercury": 22031.868551,
    "venus": 324858.592,
    "mars": 42828.375816,
    "jupiter": 126712764.1,
    "saturn": 37940584.8418,
}
NOMINAL = np.array([-14.27275594324, 0.0679988443153, -9.663467295468])
COLUMNS = [
    "x",
    "y",
    "z",
    "vx",
    "vy",
    "vz",
    "A1",
    "A2",
    "A3",
    "A3_drift",
    "A3_cos",
    "A3_sin",
]


def inputs():
    base = ROOT.parent / "dynamics"
    obs = pd.read_csv(base / "xy20_astrometry.csv", dtype={"station": str})
    assert len(obs) == 79
    for station, g in obs.groupby("station"):
        orig = base / "raw" / f"xy20_{station}.txt"
        if orig.exists():
            t = orig.read_text(encoding="utf-8")
            assert "JPL#25" in t
            lines = list(
                csv.reader(t.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines())
            )
        else:
            tl = " ".join(f"{v:.9f}" for v in g.jd)
            lines = load_raw(
                "obs_" + station,
                COMMAND="'2013 XY20;'",
                CENTER="'" + station + "@399'",
                EPHEM_TYPE="OBSERVER",
                TLIST="'" + tl + "'",
                QUANTITIES="'1,20'",
                ANG_FORMAT="DEG",
                TIME_DIGITS="FRACSEC",
                EXTRA_PREC="YES",
                CAL_FORMAT="JD",
            )
        table = np.asarray([[r[0], r[3], r[4], r[5]] for r in lines], float)
        assert np.max(abs(table[:, 0] - g.jd.to_numpy())) < 1e-8
        obs.loc[g.index, ["ra_obs", "dec_obs", "r_au"]] = table[:, 1:]
    old = obs[
        [
            "jd",
            "station",
            "ra_obs",
            "dec_obs",
            "r_au",
            "sig_ra",
            "sig_dec",
            "jpl_ra",
            "jpl_dec",
        ]
    ].copy()
    old["sample"] = np.where(old.station == "T12", "T12", "other")
    img = pd.read_csv(ROOT / "images.csv", dtype={"station": str})
    new = pd.read_csv(ROOT / "measurements.csv", dtype={"station": str})
    new = new.merge(img, on=["jd", "station", "filename"], validate="one_to_one")
    new["sig_ra"] = new["sig_dec"] = 0.15
    new["sample"] = "Mayall"
    d = pd.concat([old, new[old.columns]]).sort_values("jd").reset_index(drop=True)
    d["day"] = np.floor(d.jd + 0.5).astype(int)
    d["night"] = d.station + "_" + d.day.astype(str)
    d["range_km"] = d.r_au * AU
    d["emit"] = Time(d.jd, format="jd", scale="utc").tdb.jd - d.range_km / C / DAY
    return d


def basis(d):
    a, b = np.deg2rad(d[["ra_obs", "dec_obs"]].to_numpy().T)
    east = np.column_stack([-np.sin(a), np.cos(a), np.zeros_like(a)])
    north = np.column_stack([-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)])
    return np.stack([east, north], axis=1), np.cross(east, north)


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def phase_frame(tab):
    row = tab["target"][tab["target"][:, 0] == EPOCH][0]
    axis = unit(row[1:4])
    plane = unit(np.cross(row[1:4], row[4:7]))
    return np.stack([axis, np.cross(plane, axis)], axis=1)


def design(d, tab, step=1):
    """Integrate state, r^-2 and varying normal-force sensitivities in ICRF."""
    t = tab["target"][::step, 0]
    x = tab["target"][::step, 1:4]
    v = tab["target"][::step, 4:7]
    radial = unit(x)
    normal = unit(np.cross(x, v))
    trans = np.cross(normal, radial)
    f = (
        np.stack([radial, trans, normal], axis=2)
        * ((AU / np.linalg.norm(x, axis=1)) ** 2 * AU * 1e-11)[:, None, None]
    )
    J = np.zeros_like(f)
    phase = radial @ phase_frame(tab)
    extra = np.column_stack([(t - EPOCH) / 1000, phase])
    f = np.concatenate([f, f[:, :, 2:3] * extra[:, None, :]], axis=2)
    for name, gm in GM.items():
        off = x if name == "sun" else x - tab[name][::step, 1:4]
        u = unit(off)
        J += (
            gm
            * DAY**2
            / np.linalg.norm(off, axis=1)[:, None, None] ** 3
            * (3 * u[:, :, None] * u[:, None, :] - np.eye(3))
        )
    spline = CubicSpline(t, np.concatenate([J, f], axis=2))

    def deriv(t, z):
        mat = z.reshape(6, 12)
        out = np.empty_like(mat)
        jb = spline(t)
        out[:3] = mat[3:]
        out[3:] = jb[:, :3] @ mat[:3]
        out[3:, 6:] += jb[:, 3:]
        return out.ravel()

    initial = np.zeros((6, 12))
    initial[:6, :6] = np.eye(6)
    tt = d.emit.to_numpy()
    P = np.empty((len(tt), 3, 12))
    for mask, endpoint in ((tt < EPOCH, tt.min()), (tt >= EPOCH, tt.max())):
        sol = solve_ivp(
            deriv,
            (EPOCH, endpoint),
            initial.ravel(),
            method="DOP853",
            rtol=3e-11,
            atol=2e-12,
            dense_output=True,
            max_step=1.0,
        )
        assert sol.success
        P[mask] = sol.sol(tt[mask]).T.reshape(-1, 6, 12)[:, :3, :]
    tangent, los = basis(d)
    vel = CubicSpline(t, v)(tt)
    P -= (
        vel[:, :, None]
        * np.einsum("ni,nij->nj", los, P)[:, None, :]
        / (C + (vel * los).sum(axis=1))[:, None, None]
    )
    D = tangent @ P * (RAD / d.range_km.to_numpy()[:, None, None])
    return D.reshape(-1, 12)


def run():
    d = inputs()
    tab = get_vectors()
    D = design(d, tab)
    d.to_csv(ROOT / "positions.csv", index=False)
    pd.DataFrame(D, columns=COLUMNS).to_csv(ROOT / "design.csv", index=False)
    print("observations", len(d), "clusters", d.night.nunique())
    print(
        d.groupby("night")
        .agg({"jpl_ra": "mean", "jpl_dec": "mean", "jd": "size"})
        .to_string()
    )


if __name__ == "__main__":
    run()
