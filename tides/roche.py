"""Volume-conserving Roche surface and harmonic projection of both stars."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.constants import GM_sun, R_sun

from passbands import (
    MSTAR,
    PERIOD,
    ROOT,
    RSTAR,
    SPEED,
    TSTAR,
    WD0,
    K,
    atmosphere,
    beaming,
    wd,
)

GM = GM_sun.value
RS = R_sun.value
OMEGA = 2 * np.pi / (PERIOD * 86400)
HMAX = 6


@dataclass(frozen=True)
class Binary:
    mass: float = WD0
    m: float = MSTAR
    radius: float = RSTAR
    temperature: float = TSTAR
    exponent: float = 0.08
    i: float | None = None

    @property
    def a(self):
        return (GM * (self.mass + self.m) / OMEGA**2) ** (1 / 3) / RS

    @property
    def sini(self):
        if self.i is not None:
            return np.sin(np.deg2rad(self.i))
        # The Gaia photocentre solution was tied to the published mass function.
        return np.cbrt(0.06321 * (self.mass + self.m) ** 2) / self.mass

    @property
    def inclination(self):
        return np.degrees(np.arcsin(self.sini))

    @property
    def tempwd(self):
        return wd(self.mass)["Twd"]

    @property
    def rwd(self):
        return np.sqrt(GM * self.mass / 10 ** (wd(self.mass)["logg"] - 2)) / RS


@lru_cache(maxsize=10)
def angular(n):
    z, w = np.polynomial.legendre.leggauss(n)
    # Mirror symmetry about the x-z plane. A full ring has 4n nodes.
    lon = (np.arange(2 * n) + 0.5) * np.pi / (2 * n)
    x, y = [np.sqrt(1 - z * z)[:, None] * fn(lon) for fn in (np.cos, np.sin)]
    vec = np.column_stack([x.ravel(), y.ravel(), np.repeat(z, len(lon))])
    return vec, np.repeat(w, len(lon)) / (2 * len(lon))


def potential(directions, r, q):
    # Positive Roche potential after subtracting the constant companion term.
    xyz = directions * r[:, None]
    x, y, _z = xyz.T
    dvec = xyz - np.array([1.0, 0.0, 0.0])
    dist = np.linalg.norm(dvec, axis=1)
    val = 1 / r + q * (1 / dist - x - 1) + (1 + q) * (x * x + y * y) / 2
    grad = -directions / r[:, None] ** 2 - q * dvec / dist[:, None] ** 3
    grad[:, 0] += (1 + q) * x - q
    grad[:, 1] += (1 + q) * y
    return val, grad


def surface(radius, q, n=48, sphere=False):
    dirs, w = angular(n)
    r = np.full(len(dirs), radius)
    phi = 1 / radius
    if sphere:
        return dirs * r[:, None], dirs, w, np.ones_like(w)
    # Newton solve for one potential and a common volume radius. Correct the
    # surface radius and the scalar Lagrange multiplier in the same step.
    for _ in range(10):
        value, gradient = potential(dirs, r, q)
        dphi = (gradient * dirs).sum(axis=1)
        assert np.all(dphi < 0)
        step = (phi - value) / dphi
        corr = (radius**3 - w @ (r**3 + 3 * r * r * step)) / (w @ (3 * r * r / dphi))
        phi += corr
        delta = step + corr / dphi
        r += delta
        if np.max(abs(delta)) < 1.0e-13:
            break
    value, gradient = potential(dirs, r, q)
    assert (
        np.max(abs(value - phi)) < 1.0e-9 and abs((w @ r**3) / radius**3 - 1) < 1.0e-12
    )
    # Integrate in normal space. The surface is convex well inside the
    # critical lobe. This makes the visible arc independent of local shape
    # and avoids spurious Fourier power from a moving limb.
    pos = dirs * r[:, None]
    g = np.linalg.norm(gradient, axis=1)

    def hessian(x):
        def source(v):
            d = np.linalg.norm(v, axis=1)
            outer = v[:, :, None] * v[:, None, :]
            return 3 * outer / d[:, None, None] ** 5 - np.eye(3) / d[:, None, None] ** 3

        return (
            source(x)
            + q * source(x - [1.0, 0.0, 0.0])
            + (1 + q) * np.diag([1.0, 1.0, 0.0])
        )

    normals = dirs
    for _ in range(8):
        rad = np.linalg.norm(pos, axis=1)
        value, gradient = potential(pos / rad[:, None], rad, q)
        hess = hessian(pos)
        jac = np.zeros((len(g), 4, 4))
        jac[:, :3, :3] = hess
        jac[:, :3, 3] = normals
        jac[:, 3, :3] = gradient
        residual = np.column_stack([gradient + g[:, None] * normals, value - phi])
        step = np.linalg.solve(jac, -residual[:, :, None])[:, :, 0]
        if np.max(abs(step[:, :3])) < 1.0e-14:
            break
        pos += step[:, :3]
        g += step[:, 3]
    assert (
        np.max(abs(value - phi)) < 1.0e-9
        and np.max(abs(gradient + normals * g[:, None])) < 1.0e-7
    )
    # Gaussian curvature K = n^T adj(H) n / |grad|^2. dA = dOmega/K.
    # The last row of the bordered Hessian here is -g n.
    curvature = np.linalg.det(jac) / g**3
    assert (curvature > 0).all()
    area = w / (curvature * radius**2)
    assert abs(area @ np.sum(pos * normals, axis=1) / radius - 1) < 1.0e-9
    return pos, normals, area, g * radius**2


def shape(b, n=48, companion=False, sphere=False):
    mass, other, r, t = (
        (b.mass, b.m, b.rwd, b.tempwd)
        if companion
        else (b.m, b.mass, b.radius, b.temperature)
    )
    other_r, other_t = (b.radius, b.temperature) if companion else (b.rwd, b.tempwd)
    radius = r / b.a
    x, normal, a, g = surface(radius, other / mass, n, sphere)
    delta = np.array([1.0, 0.0, 0.0]) - x
    dist = np.linalg.norm(delta, axis=1)
    incident = np.maximum((delta * normal).sum(axis=1), 0.0) / dist**3
    # Energy flux arriving at the receiving surface in units of sigma T_ref^4.
    heat = incident * (other_t / t) ** 4 * (other_r / b.a) ** 2
    lbol = g ** (4 * b.exponent)
    lbol /= a @ lbol
    local = t * lbol**0.25
    warm = t * (lbol + heat) ** 0.25
    logg = np.log(g * (GM * mass / (r * RS) ** 2) / 1000.0)  # reference log g = 5 (cgs)
    return {
        "pos": x,
        "norm": normal,
        "area": a,
        "g": g,
        "temp": local,
        "hot": warm,
        "ln_g": logg,
        "irr": incident,
        "heat": heat,
        "r": radius,
    }


@lru_cache(maxsize=20)
def phase_nodes(m):
    return np.polynomial.legendre.leggauss(m)


def project(b, s, band, companion=False, m=48, mode="grid"):
    # mu = A + B cos(theta-delta) is visible when |theta-delta| < width.
    # Integrate only that arc. The result is a Fourier series in cos(n theta).
    # All sine terms vanish by the y -> -y symmetry.
    normal = s["norm"]
    area = s["area"]
    nx, ny, nz = normal.T
    A = nz * np.sqrt(1 - b.sini**2)
    B = np.hypot(nx, ny) * b.sini
    width = np.arccos(np.clip(-A / np.maximum(B, 1.0e-14), -1.0, 1.0))
    angle = np.arctan2(-ny, nx)
    u, w = phase_nodes(m)
    arg = width[:, None] * (u + 1) * 0.5
    mu = np.maximum(A[:, None] + B[:, None] * np.cos(arg), 0.0)
    weight = mu * area[:, None] * width[:, None] * (w / (2 * np.pi))
    if companion:
        # Simplified limb law for a very faint, nearly spherical companion.
        a = 0.45 if band == "TESS" else 0.15
        ld = 1 - a * (1 - mu)
        planck_b = beaming(band, b.mass)["b_wd"]
        base = ld * (1 + planck_b * np.log(s["temp"][:, None] / b.tempwd))
        added = ld * planck_b * np.log(s["hot"] / s["temp"])[:, None]
    else:
        grid, i, dt, dg = atmosphere(band)
        if mode in ["grid", "thermal_only"]:
            it = np.interp(mu, grid, i)
            ct = np.interp(mu, grid, dt)
            cg = np.interp(mu, grid, dg)
            if mode == "thermal_only":
                cg *= 0.0
        elif mode == "linear":
            it = 1 - (0.4973 if band == "TESS" else 0.15) * (1 - mu)
            cg = 0.0
            ct = it * beaming(band, b.mass)["b_planck"]
        elif mode == "uniform":
            it = np.ones_like(mu)
            cg = 0.0
            ct = np.zeros_like(mu)
        else:
            raise ValueError(mode)
        base = it + ct * np.log(s["temp"][:, None] / 3200.0) + cg * s["ln_g"][:, None]
        added = ct * np.log(s["hot"] / s["temp"])[:, None]
        if (base[mu > 0.08] < 0).any():
            raise ValueError("Check atmosphere interpolation")
        base = np.clip(base, 0.0, None)

    def coeff(image):
        return np.array(
            [
                np.sum(image * weight * np.cos(h * arg) * np.cos(h * angle)[:, None])
                * (2 if h else 1)
                for h in range(HMAX + 1)
            ]
        )

    normal = coeff(base)
    thermal = coeff(added)
    # Lambert reflection for incident band flux. Use a separate albedo endpoint.
    refl = 4 * s["r"] ** 2 * coeff(s["irr"][:, None])
    sign = (-1.0) ** np.arange(HMAX + 1) if companion else np.ones(HMAX + 1)
    return sign * normal / normal[0], sign * thermal / normal[0], sign * refl


def terms(b, band, primary, secondary, m=48, mode="grid"):
    atm = beaming(band, b.mass)
    star, heat_m, ref_m = project(b, primary, band, False, m, mode)
    white, heat_wd, ref_wd = project(b, secondary, band, True, m, mode)
    beta = atm["wd_frac"]
    tide = (1 - beta) * star + beta * white
    heating = (1 - beta) * heat_m + beta * heat_wd
    bounce = beta * ref_m + (1 - beta) * ref_wd
    beam = (1 - beta) * atm["b_m"] * K / SPEED * star - beta * atm[
        "b_wd"
    ] * K / SPEED * b.m / b.mass * white
    return {
        "tide": tide,
        "warm_m": (1 - beta) * heat_m,
        "warm_wd": beta * heat_wd,
        "heat": heating,
        "reflect_m": beta * ref_m,
        "reflect_wd": (1 - beta) * ref_wd,
        "reflect": bounce,
        "beam": beam,
    }


def synthesize(t, theta, albedo=0.0, h=0.0, k=0.0):
    # First-order eccentricity sensitivity for the leading tidal term.
    phases = theta + 2 * h * (np.cos(theta) - 1) + 2 * k * np.sin(theta)
    change = k * np.cos(theta) - h * np.sin(theta)
    orbital = np.cos(phases[:, None] * np.arange(HMAX + 1))
    flux = orbital @ t["tide"]
    if h or k:
        flux += 3 * change * t["tide"][2] * np.cos(2 * phases)
    flux += (1 + 2 * change) * (
        orbital @ ((1 - albedo) * t["heat"] + albedo * t["reflect"])
    )
    flux += (orbital @ t["beam"]) * (np.sin(phases) - h)
    return flux


def decompose(y, theta):
    mat = np.column_stack(
        [np.ones(len(theta))]
        + [fun(n * theta) for n in range(1, 5) for fun in [np.cos, np.sin]]
    )
    c = np.linalg.lstsq(mat, y, rcond=None)[0]
    return np.array(c[1:] / c[0])


def describe(b, n=48, m=48, mode="grid", albedo=0.0, h=0.0, k=0.0, label="adopted"):
    pm = shape(b, n)
    pw = shape(b, n, True)
    result = []
    theta = 2 * np.pi * np.arange(512) / 512
    for band in ["TESS", "W2"]:
        t = terms(b, band, pm, pw, m, mode)
        y = synthesize(t, theta, albedo, h, k)
        co = decompose(y, theta)
        out = {
            "case": label,
            "band": band,
            "mass": b.mass,
            "primary": b.m,
            "radius": b.radius,
            "incl": b.inclination,
            "a": b.a,
            "temp": b.temperature,
            "exponent": b.exponent,
            "WD_radius": b.rwd,
            "WD_temperature": b.tempwd,
            "velocity": b.radius * RS * OMEGA * b.sini / 1000,
            "n": n,
            "m": m,
            "law": mode,
            "albedo": albedo,
            "h": h,
            "k": k,
            "max_heat_M": pm["heat"].max(),
            "max_heat_WD": pw["heat"].max(),
            "max_delta_T_M": (pm["hot"] - pm["temp"]).max(),
            "max_delta_T_WD": (pw["hot"] - pw["temp"]).max(),
            "min_radius_M": np.linalg.norm(pm["pos"], axis=1).min() * b.a,
            "max_radius_M": np.linalg.norm(pm["pos"], axis=1).max() * b.a,
        }
        for key in ["tide", "warm_m", "warm_wd", "reflect_m", "reflect_wd"]:
            for j in [1, 2, 3, 4]:
                out[f"{key}_C{j}"] = 1.0e6 * t[key][j]
        out["beam_S1"] = 1.0e6 * t["beam"][0]
        for j in [1, 2, 3, 4]:
            out[f"C{j}"] = 1.0e6 * co[2 * j - 2]
            out[f"S{j}"] = 1.0e6 * co[2 * j - 1]
        result.append(out)
    return result


if __name__ == "__main__":
    entries = []
    for n, m in [(24, 24), (48, 48), (72, 80), (96, 112)]:
        entries += describe(
            Binary(), n, m, label="adopted" if n == 48 else "resolution"
        )
    for option in [
        {"albedo": 1.0, "label": "diffuse"},
        {"mode": "linear", "label": "linear"},
        {"mode": "thermal_only", "label": "no_gravity_slope"},
        {"h": 0.0037557837, "k": 0.0028734587, "label": "rv_eccentric"},
    ]:
        entries += describe(Binary(), **option)
    for mass in [0.64, 0.747, 0.902, 1.03]:
        entries += describe(Binary(mass=mass), label="mass")
    for r in [0.28, 0.30, 0.32, 0.33]:
        entries += describe(Binary(radius=r), label="radius")
    for exp in [0.0, 0.05, 0.11]:
        entries += describe(Binary(exponent=exp), label="exponent")
    df = pd.DataFrame(entries)
    print(
        df[
            [
                "case",
                "band",
                "incl",
                "radius",
                "C1",
                "S1",
                "C2",
                "S2",
                "C3",
                "S3",
                "C4",
                "S4",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    df.to_csv(
        ROOT / "models_orbit.csv",
        index=False,
        float_format="%.11g",
        lineterminator="\n",
    )
