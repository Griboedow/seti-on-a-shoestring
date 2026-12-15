"""Check first-order sky offsets with a nonlinear forward integration of differences."""

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

from compare import read
from design import (
    AU,
    COLUMNS,
    DAY,
    EPOCH,
    GM,
    NOMINAL,
    RAD,
    ROOT,
    C,
    basis,
    phase_frame,
    unit,
)
from vectors import get_vectors


def propagate(d, par):
    tab = get_vectors()
    keys = list(GM)
    # Integrate all fitted perturbations against one interpolated reference orbit.
    pos = np.stack([tab["target"][:, 1:4], *[tab[k][:, 1:4] for k in keys[1:]]], axis=1)
    vel = np.stack([tab["target"][:, 4:7], *[tab[k][:, 4:7] for k in keys[1:]]], axis=1)
    arc = CubicHermiteSpline(tab["target"][:, 0], pos, vel * DAY)
    mu = np.array(list(GM.values())) * DAY**2
    frame = phase_frame(tab)

    def forcing(r, v, b, t):
        R = unit(r)
        N = unit(np.cross(r, v))
        T = np.cross(N, R)
        A3 = (
            b[:, 2:3]
            + b[:, 3:4] * ((t - EPOCH) / 1000)
            + np.sum((R @ frame) * b[:, 4:6], axis=1, keepdims=True)
        )
        return (
            (R * b[:, 0:1] + T * b[:, 1:2] + N * A3)
            * (AU / np.linalg.norm(r, axis=-1, keepdims=True)) ** 2
            * AU
            * 1e-11
        )

    base = np.array([[*NOMINAL, 0.0, 0.0, 0.0]])

    def deriv(t, z):
        Z = z.reshape(-1, 6)
        dx = Z[:, :3]
        dv = Z[:, 3:]
        body = arc(t)
        x = body[0]
        v = arc(t, 1)[0]
        acc = forcing(x + dx, v + dv, par[:, 6:], t) - forcing(
            x[None, :], v[None, :], base, t
        )
        off = x - body
        off[0] = x
        s = np.sum(off * off, axis=1)
        # Exact difference (d+dx)/|d+dx|^3 - d/|d|^3 without cancellation.
        q = np.expm1(
            -1.5 * np.log1p(((dx * dx).sum(axis=1, keepdims=True) + 2 * dx @ off.T) / s)
        )
        weights = mu / s**1.5
        acc -= dx * ((1 + q) @ weights)[:, None] + (q * weights) @ off
        return np.hstack([dv, acc]).ravel()

    tt = d.emit.to_numpy()
    P = np.empty((len(tt), len(par), 3))
    for use, endpoint in ((tt < EPOCH, tt.min()), (tt >= EPOCH, tt.max())):
        sol = solve_ivp(
            deriv,
            (EPOCH, endpoint),
            par[:, :6].ravel(),
            method="DOP853",
            rtol=3e-10,
            atol=1e-11,
            dense_output=True,
            max_step=2.0,
        )
        assert sol.success
        P[use] = sol.sol(tt[use]).T.reshape(-1, len(par), 6)[:, :, :3]
    tangent, los = basis(d)
    vel = arc(tt, 1)[:, 0, :] / DAY
    P -= (
        vel[:, None, :]
        * np.sum(los[:, None, :] * P, axis=-1, keepdims=True)
        / (C + (vel * los).sum(axis=1))[:, None, None]
    )
    depth = d.range_km.to_numpy()[:, None] + np.sum(P * los[:, None, :], axis=-1)
    proj = tangent @ P.transpose(0, 2, 1)
    return (np.arctan2(proj, depth[:, None, :]) * RAD).reshape(-1, len(par))


def run():
    d, D = read()
    fits = pd.read_csv(ROOT / "fits.csv")
    cv = pd.read_csv(ROOT / "held_out.csv")
    all_models = pd.concat([fits, cv], ignore_index=True)
    params = all_models[COLUMNS].to_numpy()
    nonlinear = propagate(d, params)
    linear = D @ params.T - (D[:, 6:9] @ NOMINAL)[:, None]
    obs = d[["jpl_ra", "jpl_dec"]].to_numpy().ravel()
    result = all_models[
        ["model", "balanced", "train", "coverage", "by", "omitted"]
    ].copy()
    for i, r in result.iterrows():
        if isinstance(r["by"], str):
            mask = d[r["by"]].eq(r.omitted).to_numpy()
        else:
            mask = ~d["sample"].isin(r.train.split("+")).to_numpy()
            if not mask.any():
                mask[:] = True

        def dist(value, mask=mask):
            return np.linalg.norm(value.reshape(-1, 2)[mask], axis=1)

        result.loc[i, "linear_rms"] = np.sqrt(np.mean(dist(obs - linear[:, i]) ** 2))
        result.loc[i, "nonlinear_rms"] = np.sqrt(
            np.mean(dist(obs - nonlinear[:, i]) ** 2)
        )
        result.loc[i, "max_change"] = dist(nonlinear[:, i] - linear[:, i]).max()
    result.to_csv(ROOT / "nonlinear.csv", index=False)
    print(result.groupby("model").max_change.agg(["max", "median"]))
    print(result.nlargest(10, "max_change").to_string(index=False))


if __name__ == "__main__":
    run()
