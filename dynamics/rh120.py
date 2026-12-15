"""Local differential orbit fit to public optical astrometry of 2006 RH120."""

import csv

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from population import sbdb
from retrieve import cache, get_lines, obs_ephem, root, vector_ephem

AU = 149597870.700
DAY = 86400.0
GM_S = 132712440041.2794
GM_E = 398600.435507
GM_M = 4902.800118
RAD = 180 / np.pi
GMS = GM_S * DAY**2


def rows(s):
    return list(csv.reader(s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()))


def measurements():
    obs = get_lines()
    for sta, t in zip(sorted({o["station"] for o in obs}), obs_ephem(obs), strict=True):
        assert "JPL#55" in t
        for o, rec in zip(
            [o for o in obs if o["station"] == sta], rows(t), strict=True
        ):
            assert abs(float(rec[0]) - o["jd"]) < 1e-8
            o.update(
                ra_ref=float(rec[3]), dec_ref=float(rec[4]), range_km=float(rec[5]) * AU
            )
    d = pd.DataFrame(obs)
    d["day"] = d.jd.add(0.5).astype(int)
    d["window"] = (
        pd.factorize(Time(d.jd, format="jd").iso.astype(str).astype("U7"))[0] + 1
    )
    d["night"] = d.station + "_" + d.day.astype(str)
    d["rra"] = ((d.ra - d.ra_ref + 180) % 360 - 180) * 3600 * np.cos(
        np.deg2rad(d.dec_ref)
    ) - d.bias_ra
    d["rdec"] = (d.dec - d.dec_ref) * 3600 - d.bias_dec
    d["radius"] = np.hypot(d.rra, d.rdec)
    d["esa_radius"] = np.hypot(d.esa_ra, d.esa_dec)
    d["tdb_emit"] = (
        Time(d.jd, scale="utc", format="jd").tdb.jd - d.range_km / 299792.458 / DAY
    )
    return d


def ephemerides():
    vector_ephem()
    a = []
    for f in ("asteroid", "moon", "sun"):
        raw = (cache / ("geo_" + f + ".txt")).read_text(encoding="utf-8")
        if f == "asteroid":
            assert "JPL#55" in raw
        tab = np.array([[r[0], *r[2:8]] for r in rows(raw)], float)
        if a:
            assert np.array_equal(a[0][:, 0], tab[:, 0])
        a.append(tab)
    return a


def design(d, tab, step=1):
    # Linearize a change in the initial state and RTN acceleration about Horizons.
    # Position is in km, time in days, model parameters in 10^-11 au/day^2.
    ast, moon, sun = [t[::step] for t in tab]
    tgrid = ast[:, 0]
    x = ast[:, 1:4]
    v = ast[:, 4:7] * DAY
    r = x - sun[:, 1:4]
    u = v - sun[:, 4:7] * DAY
    unit = lambda w: w / np.linalg.norm(w, axis=1)[:, None]
    radial = unit(r)
    normal = unit(np.cross(r, u))
    trans = np.cross(normal, radial)
    rs = np.linalg.norm(r, axis=1)
    a = 1 / ((2 / rs - (u * u).sum(axis=1) / GMS) * AU)
    # Feedback basis: larger-than-Earth osculating a produces a braking command.
    # A positive fitted coefficient is necessary for restoring behavior.
    basis = np.stack(
        [radial, trans, normal, -trans * ((a - 1) / 0.01)[:, None]], axis=-1
    )
    basis *= ((AU / rs) ** 2 * AU * 1e-11)[:, None, None]
    J = np.zeros((len(x), 3, 3))
    for gm, off in [(GM_E, x), (GM_M, x - moon[:, 1:4]), (GM_S, r)]:
        vec = unit(off)
        J += (
            gm
            * DAY**2
            / np.linalg.norm(off, axis=1)[:, None, None] ** 3
            * (3 * vec[:, :, None] * vec[:, None, :] - np.eye(3))
        )
    # Solar and terrestrial tide gradients are smooth on the tabulation grid.
    spline = CubicSpline(tgrid, np.concatenate([J, basis], axis=2))
    t0 = 2454098.5

    def deriv(t, z):
        mat = z.reshape(6, 10)
        out = np.empty_like(mat)
        jb = spline(t)
        out[:3] = mat[3:]
        out[3:] = jb[:, :3] @ mat[:3]
        out[3:, 6:] += jb[:, 3:]
        return out.ravel()

    initial = np.zeros((6, 10))
    initial[:6, :6] = np.eye(6)
    tt = d.tdb_emit.to_numpy()
    P = np.empty((len(tt), 3, 10))
    for mask, endpoint in ((tt < t0, tt.min()), (tt >= t0, tt.max())):
        s = solve_ivp(
            deriv,
            (t0, endpoint),
            initial.ravel(),
            method="DOP853",
            rtol=4e-11,
            atol=2e-12,
            dense_output=True,
            max_step=0.5,
        )
        assert s.success
        P[mask] = s.sol(tt[mask]).T.reshape(-1, 6, 10)[:, :3, :]
    # Astrometric RA*cos(dec), Dec in arcsec; differential light time.
    ra = np.deg2rad(d.ra_ref.to_numpy())
    dec = np.deg2rad(d.dec_ref.to_numpy())
    east = np.column_stack([-np.sin(ra), np.cos(ra), ra * 0])
    north = np.column_stack(
        [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    )
    los = np.cross(east, north)
    vel = CubicSpline(tgrid, u / DAY)(tt)
    P -= (
        vel[:, :, None]
        * np.einsum("ni,nij->nj", los, P)[:, None, :]
        / (299792.458 + (vel * los).sum(axis=1))[:, None, None]
    )
    D = (
        np.stack([east, north], axis=1)
        @ P
        * (RAD * 3600 / d.range_km.to_numpy()[:, None, None])
    )
    d["a_au"] = CubicSpline(tgrid, a)(tt)
    sel = (tgrid >= tt.min()) & (tgrid <= tt.max())
    print(
        "a(t), min max, below, crossings",
        a[sel].min(),
        a[sel].max(),
        (a[sel] < 1).mean(),
        np.sum(np.diff(np.sign(a[sel] - 1)) != 0),
    )
    return D.reshape(-1, 10)


def solve(d, D):
    # The reference solution already includes these three forces.
    nom = (
        sbdb()
        .loc[lambda t: t.pdes == "2006 RH120", ["A1", "A2", "A3"]]
        .to_numpy()
        .ravel()
        * 1e11
    )
    y = d[["rra", "rdec"]].to_numpy().ravel() + D[:, 6:9] @ nom
    sig = d[["sig_ra", "sig_dec"]].to_numpy().ravel()
    group = d.night.to_numpy().repeat(2)
    labels = d.window.to_numpy().repeat(2)
    # Limit the influence of repeated measurements from a single site on one date.
    n = d.groupby("night").night.transform("size").to_numpy().repeat(2)

    def fit(cols, mask, weighted=True):
        X = D[:, cols]
        w = 1 / (sig * np.sqrt(n)) if weighted else 1 / sig
        B = X[mask] * w[mask, None]
        Y = y[mask] * w[mask]
        b, _, rank, _ = np.linalg.lstsq(B, Y, rcond=None)
        assert rank == len(cols)
        err = y - X @ b
        # CR1 sandwich estimator; number of clusters is small.
        g = group[mask]
        unique = np.unique(g)
        pinv = np.linalg.pinv(B)
        scores = np.array(
            [
                pinv[:, g == key] @ (w[mask][g == key] * err[mask][g == key])
                for key in unique
            ]
        )
        cov = (
            scores.T
            @ scores
            * len(unique)
            / (len(unique) - 1)
            * (len(Y) - 1)
            / (len(Y) - len(cols))
        )
        return b, np.sqrt(np.diag(cov)), err.reshape(-1, 2), np.linalg.cond(B)

    models = {
        "gravity": list(range(6)),
        "radial": list(range(7)),
        "smooth": list(range(9)),
        "feedback": list(range(10)),
    }
    report = []
    for weighted in [True, False]:
        for label, cols in models.items():
            for holdout in [0, 1, 2, 3, 4]:
                tr = labels != holdout
                b, se, err, cond = fit(cols, tr, weighted)
                norm = np.linalg.norm(err, axis=1)
                test = (
                    (d.window == holdout).to_numpy()
                    if holdout
                    else np.ones(len(d), bool)
                )
                record = dict(
                    balance_nights=weighted,
                    model=label,
                    held_out_window=holdout,
                    median_arcsec=np.median(norm[test]),
                    rms_arcsec=np.sqrt(np.mean(norm[test] ** 2)),
                    max_arcsec=norm[test].max(),
                    condition=cond,
                )
                for k, col in enumerate(("A1", "A2", "A3", "K"), 6):
                    if k < len(b):
                        record[col] = b[k]
                        record[col + "_cluster_se"] = se[k]
                report.append(record)
                if weighted and not holdout:
                    d[label + "_ra"] = err[:, 0]
                    d[label + "_dec"] = err[:, 1]
    result = pd.DataFrame(report)
    print(
        result.loc[
            result.balance_nights
            & (
                (result.held_out_window == 0)
                | result.model.isin(["smooth", "feedback"])
            )
        ].to_string(index=False)
    )
    return result


def run():
    d = measurements()
    print(
        d.groupby("window").agg(
            {
                "radius": ["size", "median", "max"],
                "esa_radius": "median",
                "esa_used": "sum",
                "night": "nunique",
                "station": "nunique",
            }
        )
    )
    print(d.radius.median(), d.esa_radius.median())
    tab = ephemerides()
    D = design(d, tab)
    r = solve(d, D)
    print(d.groupby("window").a_au.agg(["min", "max"]))
    d.to_csv(root / "rh120_astrometry.csv", index=False)
    r.to_csv(root / "rh120_fits.csv", index=False)


if __name__ == "__main__":
    run()
