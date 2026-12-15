"""Retrospective bounds for arbitrary cool regions on a synchronous Roche surface.

For a fixed geometry every photometric basis coefficient, including the average
flux, is affine in the covering fraction of each surface cell. Linear programs
allow all longitudes and latitudes at once, subject to physical box constraints.
"""

from dataclasses import dataclass
from functools import cache

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy import sparse
from scipy.optimize import linprog

from infrared import combine
from observe import LABELS, angle, save
from passbands import SPEED, K, atmosphere, beaming, photons, spectral_grid
from retrieve import PARENT, ROOT, SCR, name_at
from retrieve_cool import SPOTS
from roche import Binary, shape, synthesize, terms


@cache
def contrast(band, temp):
    w, grid = spectral_grid()
    d = grid[3200, 5.0]
    steps = np.linspace(0.0, 1.0, 1001)
    reference = np.interp(steps, d["mu"], d[band], left=0.0)
    with fits.open(SCR / name_at(temp, 5.0), memmap=False) as ff:
        h = ff[0].header
        x = (h["CRVAL1"] + np.arange(h["NAXIS1"]) * h["CDELT1"]) / 10
        assert np.array_equal(x, w) and h["PHXTEFF"] == temp and h["PHXLOGG"] == 5.0
        cold = photons(band, w, ff[0].data.astype(float))
        intens = np.interp(steps, ff[1].data.astype(float), cold, left=0.0)
    ratio = np.trapezoid(intens * steps, steps) / np.trapezoid(reference * steps, steps)
    diff = np.divide(
        reference - intens, reference, out=np.zeros_like(reference), where=reference > 0
    )
    return steps, diff, ratio


@dataclass
class FluxBasis:
    # Absolute coefficients are base - loss @ filling. First row is the mean.
    base: np.ndarray
    loss: np.ndarray

    def scaled(self, f):
        raw = self.base - self.loss @ f
        assert raw[0] > 0.1
        return raw[1:] / raw[0]

    def project(self, vector):
        return FluxBasis(
            np.array([self.base[0], vector @ self.base[1:]]),
            np.stack([self.loss[0], vector @ self.loss[1:]]),
        )

    def constraints(self, target):
        y = np.atleast_1d(target)
        return self.loss[1:] - y[:, None] * self.loss[0], self.base[1:] - y * self.base[
            0
        ]


def matrix(b, body, t, band, temps, angles, weights=None, order=4):
    # Duplicate the quadrature over the second half of the Roche surface.
    normal = body["norm"]
    normals = np.vstack([normal, normal * [1.0, -1.0, 1.0]])
    area = np.tile(body["area"], 2) / 2.0
    view = np.column_stack(
        [
            np.cos(angles) * b.sini,
            -np.sin(angles) * b.sini,
            np.full(len(angles), np.sqrt(1 - b.sini**2)),
        ]
    )
    mu = np.maximum(view @ normals.T, 0.0)
    nodes, base, dt, dg = atmosphere(band)
    temp = np.tile(np.log(body["temp"] / 3200.0), 2)
    extra = np.tile(np.log(body["hot"] / body["temp"]), 2)
    grav = np.tile(body["ln_g"], 2)
    intensity = np.maximum(
        np.interp(mu, nodes, base)
        + np.interp(mu, nodes, dt) * temp
        + np.interp(mu, nodes, dg) * grav,
        0.0,
    )
    weight = mu * area
    # Mean flux of the same unheated surface on a full orbit. Actual WISE
    # visits sample only some longitudes, so normalize these to the grid value.
    if weights is None:
        norm = np.mean(np.sum(weight * intensity, axis=1))
    else:
        norm = weights[1]
    intensity += np.interp(mu, nodes, dt) * extra
    spec = beaming(band, b.mass)
    light = (1 - spec["wd_frac"]) * intensity * weight / norm
    light *= 1.0 + spec["b_m"] * (K / SPEED) * np.sin(angles)[:, None]
    X = np.column_stack(
        [np.ones(len(angles))]
        + [fun(k * angles) for k in range(1, order + 1) for fun in [np.cos, np.sin]]
    )
    W = np.ones(len(angles)) if weights is None else weights[0]
    A = np.linalg.solve(X.T @ (W[:, None] * X), X.T * W)
    base = A @ synthesize(t, angles)
    loss = np.hstack(
        [A @ (light * np.interp(mu, *contrast(band, temp)[:2])) for temp in temps]
    )
    return FluxBasis(base, loss), area / area.sum(), norm


class Assignment:
    def __init__(self, area, temps):
        self.temps = temps
        self.area = np.tile(area, len(temps))
        self.ineq = None
        self.limit = None
        if len(temps) > 1:
            self.ineq = sparse.hstack(
                [sparse.eye(len(area))] * len(temps), format="csr"
            )
            self.limit = np.ones(len(area))

    def best(self, c, condition=None):
        # Scale the small entries so feasibility tolerance stays well below 1 ppm.
        A, y = (
            (None, None) if condition is None else tuple(x * 1.0e5 for x in condition)
        )
        fit = linprog(
            c * 1.0e5,
            A_ub=self.ineq,
            b_ub=self.limit,
            A_eq=A,
            b_eq=y,
            bounds=(0, 1),
            method="highs",
        )
        if fit.status == 2:
            return None
        assert fit.success, fit.message
        if A is not None:
            assert np.max(abs(A @ fit.x - y)) < 1.0e-4
        return fit.x

    def extremum(self, basis, condition=None, sign=1.0):
        # Dinkelbach iteration. Minimize sign * flux ratio over the feasible set.
        r = 0.0
        for _ in range(20):
            c = sign * (r * basis.loss[0] - basis.loss[1])
            f = self.best(c, condition)
            if f is None:
                return None
            value = basis.scaled(f)[0]
            if abs(r - value) < 1.0e-10:
                return value
            r = value
        raise ArithmeticError("Fractional-program convergence")


def subset(basis, idx):
    return FluxBasis(basis.base, basis.loss[:, idx])


def solve(b=None, n=24, m=256):
    if b is None:
        b = Binary()
    tdata = pd.read_csv(ROOT / "seasons.csv").query(
        "variant=='standard' and season!='mean'"
    )
    wise = pd.read_csv(PARENT / "phase/wise.csv").query(
        "quality and source=='LHS1817' and band==2"
    )
    early = pd.read_csv(ROOT / "cryo.csv").query("source=='LHS1817' and terms==1")
    body = shape(b, n)
    white = shape(b, n, companion=True)
    t = {band: terms(b, band, body, white) for band in ["TESS", "W2"]}
    angles = 2 * np.pi * np.arange(m) / m
    optical, area, _ = matrix(b, body, t["TESS"], "TESS", SPOTS, angles)
    _, _, norm = matrix(b, body, t["W2"], "W2", SPOTS, angles)
    measured = {}
    for season, g in wise.groupby("run"):
        tt, _, se = combine(g)
        measured[season], _, _ = matrix(
            b, body, t["W2"], "W2", SPOTS, angle(tt), (se**-2, norm), order=1
        )

    rows = []
    for temps in [*((v,) for v in SPOTS), SPOTS]:
        what = "+".join(map(str, temps))
        idx = np.repeat(np.isin(SPOTS, temps), len(area))
        optical_sub = subset(optical, idx)
        lp = Assignment(area, temps)
        options = {
            "wd_mass": b.mass,
            "incl": b.inclination,
            "radius": b.radius,
            "n": n,
            "phase_nodes": m,
            "spots": what,
        }
        for _, entry in tdata.iterrows():
            target = entry[LABELS].to_numpy(dtype=float) / 1.0e6
            expected = optical_sub.constraints(target)
            f = lp.best(lp.area, expected)
            assert f is not None
            # A feasible example reproducing all eight coefficients. This
            # area uses both hemispheres, including the permanently hidden cap.
            rows.append(
                dict(
                    **options,
                    band="TESS",
                    season=entry.season,
                    scenario="C1_to_S4",
                    feasible=True,
                    min_area=lp.area @ f,
                    mean_deficit=optical_sub.loss[0] @ f / optical_sub.base[0],
                    max_error_ppm=1.0e6 * abs(optical_sub.scaled(f) - target).max(),
                )
            )

        for entry in early.itertuples():
            basis = subset(measured[entry.season], idx)
            y = np.array([entry.C1, entry.S1]) / 1.0e6
            direction = y / np.linalg.norm(y)
            oriented = basis.project(direction)
            opt = optical_sub.project(np.r_[direction, np.zeros(6)])
            peak = lp.extremum(oriented, sign=-1.0)
            # Also show a deliberately weaker 4% component in the measured
            # direction, without fixing its orthogonal component.
            for scenario, cond in [
                ("measured_C1_S1", basis.constraints(y)),
                ("projected_4pct", oriented.constraints(0.04)),
            ]:
                out = dict(
                    **options,
                    band="W2",
                    season=entry.season,
                    scenario=scenario,
                    max_aligned=peak,
                )
                f = lp.best(lp.area, cond)
                out["feasible"] = f is not None
                if f is not None:
                    check = (
                        oriented.scaled(f) - 0.04
                        if scenario == "projected_4pct"
                        else basis.scaled(f) - y
                    )
                    out.update(
                        min_area=lp.area @ f,
                        mean_deficit=basis.loss[0] @ f / basis.base[0],
                        min_TESS_projected=lp.extremum(opt, cond),
                        max_error_ppm=1.0e6 * abs(check).max(),
                    )
                rows.append(out)
    return rows


def main():
    rows = []
    for b, n, m in [
        (Binary(), 24, 256),
        (Binary(), 36, 384),
        (Binary(radius=0.32), 24, 256),
        (Binary(mass=0.747), 24, 256),
        (Binary(mass=0.902), 24, 256),
    ]:
        rows.extend(solve(b, n, m))
        print(pd.DataFrame(rows[-28:]).round(5).to_string(index=False), flush=True)
    save(pd.DataFrame(rows), "spot_bounds.csv")
    save(
        pd.DataFrame(
            [
                {"temp": temp, "band": band, "disk_ratio": contrast(band, temp)[2]}
                for temp in SPOTS
                for band in ["TESS", "W2"]
            ]
        ),
        "spot_colours.csv",
    )


if __name__ == "__main__":
    main()
