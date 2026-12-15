"""Check the first-order astrometric approximation by propagating fitted offsets."""

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

from rh120 import (
    AU,
    DAY,
    GM_E,
    GM_M,
    GM_S,
    RAD,
    design,
    ephemerides,
    measurements,
    root,
    sbdb,
)


def run():
    d = measurements()
    tab = ephemerides()
    D = design(d, tab)
    nominal = (
        sbdb()
        .loc[lambda t: t.pdes == "2006 RH120", ["A1", "A2", "A3"]]
        .to_numpy()
        .ravel()
        * 1e11
    )
    obs = d[["rra", "rdec"]].to_numpy().ravel()
    target = obs + D[:, 6:9] @ nominal
    n = d.groupby("night").night.transform("size").to_numpy().repeat(2)
    w = 1 / (d[["sig_ra", "sig_dec"]].to_numpy().ravel() * np.sqrt(n))
    fits = []
    parameters = []
    for ncols in (9, 10):
        for holdout in range(5):
            select = (d.window != holdout).to_numpy().repeat(2)
            par = np.zeros(10)
            par[:ncols] = np.linalg.lstsq(
                D[select, :ncols] * w[select, None],
                target[select] * w[select],
                rcond=None,
            )[0]
            parameters.append(par)
            fits.append(
                dict(
                    model="feedback" if ncols == 10 else "smooth",
                    held_out_window=holdout,
                )
            )
    par = np.array(parameters)
    arc = [CubicHermiteSpline(t[:, 0], t[:, 1:4], t[:, 4:7] * DAY) for t in tab]
    unit = lambda x: x / np.linalg.norm(x, axis=-1, keepdims=True)

    def ng(r, v, beta):
        R = unit(r)
        N = unit(np.cross(r, v))
        T = np.cross(N, R)
        dist = np.linalg.norm(r, axis=-1, keepdims=True)
        a = 1 / (
            (2 / dist - np.sum(v * v, axis=-1, keepdims=True) / (GM_S * DAY**2)) * AU
        )
        return (
            (
                R * beta[:, 0:1]
                + T * (beta[:, 1:2] - beta[:, 3:4] * (a - 1) / 0.01)
                + N * beta[:, 2:3]
            )
            * (AU / dist) ** 2
            * AU
            * 1e-11
        )

    base = np.array([[*nominal, 0.0]])

    def deriv(t, value):
        z = value.reshape(-1, 6)
        dx = z[:, :3]
        dv = z[:, 3:]
        x, moon, sun = [s(t) for s in arc]
        r = x - sun
        v = arc[0](t, 1) - arc[2](t, 1)
        acc = ng(r + dx, v + dv, par[:, 6:]) - ng(r[None, :], v[None, :], base)
        for gm, off in [(GM_E, x), (GM_M, x - moon), (GM_S, r)]:
            s = off @ off
            q = np.expm1(
                -1.5 * np.log1p(np.sum(dx * (dx + 2 * off), axis=1, keepdims=True) / s)
            )
            acc -= gm * DAY**2 / s**1.5 * (dx * (1 + q) + off * q)
        return np.hstack([dv, acc]).ravel()

    tt = d.tdb_emit.to_numpy()
    P = np.empty((len(tt), len(par), 3))
    epoch = 2454098.5
    for use, endpoint in ((tt < epoch, tt.min()), (tt >= epoch, tt.max())):
        out = solve_ivp(
            deriv,
            (epoch, endpoint),
            par[:, :6].ravel(),
            method="DOP853",
            rtol=2e-10,
            atol=1e-11,
            dense_output=True,
            max_step=1.0,
        )
        assert out.success
        P[use] = out.sol(tt[use]).T.reshape(-1, len(par), 6)[:, :, :3]
    ra = np.deg2rad(d.ra_ref.to_numpy())
    dec = np.deg2rad(d.dec_ref.to_numpy())
    east = np.column_stack([-np.sin(ra), np.cos(ra), ra * 0])
    north = np.column_stack(
        [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    )
    los = np.cross(east, north)
    vel = (arc[0](tt, 1) - arc[2](tt, 1)) / DAY
    P -= (
        vel[:, None, :]
        * np.sum(los[:, None, :] * P, axis=-1, keepdims=True)
        / (299792.458 + (vel * los).sum(axis=1))[:, None, None]
    )
    dep = d.range_km.to_numpy()[:, None] + np.sum(P * los[:, None, :], axis=-1)
    proj = np.stack([east, north], axis=1) @ P.transpose(0, 2, 1)
    nonlinear = (np.arctan2(proj, dep[:, None, :]) * RAD * 3600).reshape(-1, len(par))
    linear = D @ par.T - (D[:, 6:9] @ nominal)[:, None]
    for j, f in enumerate(fits):
        mask = (
            (d.window == f["held_out_window"]).to_numpy()
            if f["held_out_window"]
            else np.ones(len(d), bool)
        )
        nrm = lambda w: np.linalg.norm(w.reshape(-1, 2)[mask], axis=1)
        f["linear_median_arcsec"] = np.median(nrm(obs - linear[:, j]))
        f["nonlinear_median_arcsec"] = np.median(nrm(obs - nonlinear[:, j]))
        f["max_change_arcsec"] = nrm(nonlinear[:, j] - linear[:, j]).max()
    result = pd.DataFrame(fits)
    result.to_csv(root / "linearization_check.csv", index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    run()
