"""Use the 2020 FJ4 tracklet interleaved with 2013 XY20 to test a common clock error."""

import sys

import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from design import AU, DAY, GM, RAD, C, basis, unit
from vectors import ROOT, SCRATCH, load_raw


def observations():
    p = SCRATCH / "2020FJ4.rwo"
    if not p.exists():
        r = requests.get(
            "https://neo.ssa.esa.int/PSDB-portlet/download",
            params={"file": "2020FJ4.rwo"},
            timeout=60,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    rows = []
    for line in p.read_text().splitlines():
        if line[14:15] != "O" or line.startswith("!"):
            continue
        jd = Time(line[20:30].replace(" ", "-"), format="iso", scale="utc").jd + float(
            line[30:42]
        )
        h, m, s = map(float, line[53:65].split())
        a = 15 * (h + m / 60 + s / 3600)
        deg, m, s = map(float, line[107:118].split())
        b = (deg + m / 60 + s / 3600) * (-1 if line[106] == "-" else 1)
        rows.append(
            {
                "jd": jd,
                "station": line[183:186],
                "ra": a,
                "dec": b,
                "sig_ra": float(line[76:85]),
                "sig_dec": float(line[129:138]),
                "bias_ra": float(line[88:96]),
                "bias_dec": float(line[141:149]),
                "used": int(line[197]),
            }
        )
    d = pd.DataFrame(rows)
    assert len(d.loc[d.station == "T12"]) == 5 and d.jd.max() - d.jd.min() < 1.25
    for site, g in d.groupby("station"):
        tl = " ".join(f"{v:.9f}" for v in g.jd)
        data = load_raw(
            "fj4_" + site,
            COMMAND="'2020 FJ4;'",
            CENTER="'" + site + "@399'",
            EPHEM_TYPE="OBSERVER",
            TLIST="'" + tl + "'",
            QUANTITIES="'1,3,20'",
            ANG_FORMAT="DEG",
            TIME_DIGITS="FRACSEC",
            EXTRA_PREC="YES",
            CAL_FORMAT="JD",
        )
        table = np.asarray([[r[0], *r[3:8]] for r in data], float)
        assert np.max(abs(table[:, 0] - g.jd.to_numpy())) < 1e-8
        d.loc[g.index, ["ra_obs", "dec_obs", "dra", "ddec", "r_au"]] = table[:, 1:]
    d["east"] = (d.ra - d.ra_obs) * 3600 * np.cos(np.deg2rad(d.dec_obs)) - d.bias_ra
    d["north"] = (d.dec - d.dec_obs) * 3600 - d.bias_dec
    d["emit"] = Time(d.jd, format="jd", scale="utc").tdb.jd - d.r_au * AU / C / DAY
    d["utc"] = Time(d.jd, format="jd", scale="utc").iso
    return d


def projection(d):
    orbital = {}
    for name, obj in [("target", "2020 FJ4;"), ("moon", "301"), ("sun", "10")]:
        lines = load_raw(
            "fj4_vec_" + name,
            COMMAND="'" + obj + "'",
            CENTER="'500@399'",
            EPHEM_TYPE="VECTORS",
            START_TIME="'2020-03-24'",
            STOP_TIME="'2020-03-26'",
            STEP_SIZE="'10 m'",
            REF_PLANE="FRAME",
            OUT_UNITS="KM-S",
            VEC_TABLE="2",
            VEC_CORR="NONE",
            VEC_LABELS="NO",
        )
        orbital[name] = np.asarray([[r[0], *r[2:8]] for r in lines], float)
    t = orbital["target"][:, 0]
    x = orbital["target"][:, 1:4]
    J = np.zeros((len(t), 3, 3))
    for k in ("earth", "moon", "sun"):
        off = x if k == "earth" else x - orbital[k][:, 1:4]
        u = unit(off)
        J += (
            GM[k]
            * DAY**2
            / np.linalg.norm(off, axis=1)[:, None, None] ** 3
            * (3 * u[:, :, None] * u[:, None, :] - np.eye(3))
        )
    grad = CubicSpline(t, J)

    def deriv(t, z):
        w = z.reshape(6, 6)
        return np.vstack((w[3:], grad(t) @ w[:3])).ravel()

    tt = d.emit.to_numpy()
    sol = solve_ivp(
        deriv,
        (t[0], tt.max()),
        np.eye(6).ravel(),
        method="DOP853",
        rtol=2e-11,
        atol=1e-12,
        dense_output=True,
        max_step=0.01,
    )
    assert sol.success
    P = sol.sol(tt).T.reshape(-1, 6, 6)[:, :3, :]
    tangent, los = basis(d)
    vel = CubicSpline(t, orbital["target"][:, 4:7] - orbital["sun"][:, 4:7])(tt)
    P -= (
        vel[:, :, None]
        * np.einsum("ni,nij->nj", los, P)[:, None, :]
        / (C + (vel * los).sum(axis=1))[:, None, None]
    )
    return (tangent @ P * (RAD / (d.r_au.to_numpy() * AU))[:, None, None]).reshape(
        -1, 6
    )


def analyse(d, D):
    test = d.station.eq("T12").to_numpy()
    y = d[["east", "north"]].to_numpy().ravel()
    vel = d[["dra", "ddec"]].to_numpy() / 3600
    n = (
        d.groupby(["station", np.floor(d.jd + 0.5)])
        .station.transform("size")
        .to_numpy()
    )
    sig = d[["sig_ra", "sig_dec"]].to_numpy().ravel()
    records = []
    for method in ("all", "balanced", "esa_selected", "robust"):
        mask = (~test) & (
            (d.used.to_numpy() == 1) if method == "esa_selected" else True
        )
        take = mask.repeat(2)
        wt = 1 / sig
        if method == "balanced":
            wt = wt / np.sqrt(n.repeat(2))
        for _ in range(6 if method == "robust" else 1):
            B = D[take] * wt[take, None]
            assert np.linalg.matrix_rank(B) == 6
            b = np.linalg.lstsq(B, y[take] * wt[take], rcond=None)[0]
            delta = y - D @ b
            if method == "robust":
                r = np.linalg.norm((delta / sig).reshape(-1, 2), axis=1)
                wt = np.minimum(1, 1.5 / np.maximum(r, 0.0001)).repeat(2) ** 0.5 / sig
        for i in np.flatnonzero(test):
            e = delta.reshape(-1, 2)[i]
            v = vel[i]
            dt = (v @ e) / (v @ v)
            records.append(
                {
                    "method": method,
                    "n_train": mask.sum(),
                    "sites": d.loc[mask, "station"].nunique(),
                    "utc": d.utc[i],
                    "east": e[0],
                    "north": e[1],
                    "radius": np.linalg.norm(e),
                    "speed": np.linalg.norm(v),
                    "clock_fit_s": dt,
                    "shift_29s": 29 * np.linalg.norm(v),
                    "residual_after_29s": np.linalg.norm(e - 29 * v),
                }
            )
    a = pd.DataFrame(records)
    a.to_csv(ROOT / "clock_control.csv", index=False)
    print(a.round(3).to_string(index=False))


def run():
    if "--refresh" in sys.argv:
        d = observations()
        D = projection(d)
        d.to_csv(ROOT / "fj4_positions.csv", index=False)
        pd.DataFrame(D, columns=["x", "y", "z", "vx", "vy", "vz"]).to_csv(
            ROOT / "fj4_design.csv", index=False
        )
    d = pd.read_csv(ROOT / "fj4_positions.csv", dtype={"station": str})
    D = pd.read_csv(ROOT / "fj4_design.csv").to_numpy()
    analyse(d, D)


if __name__ == "__main__":
    run()
