"""Integrate the Agol et al. maximum-likelihood seven-planet timing solution.

Coordinates are barycentric in the reference orbital plane. The second axis
points toward the observer. The input elements specify Jacobi, not astrocentric,
orbits. Times are barycentric Julian dates relative to 2450000, in days.
"""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
from astropy.io import fits

from sources import CACHE

T0 = 7257.93115525
GM = .01720209895**2  # AU^3 / day^2 per solar mass
STAR = .0898  # solar masses, irrelevant for dimensionless transit timings
AU_C = 499.004784 / 86400.
RSUN = 695700. / 149597870.7
NAME = "bcdefgh"


def elements():
    tab = np.loadtxt(CACHE / "elements_noprior_students.txt", delimiter=",")
    assert tab.shape == (8, 7) and np.allclose(tab[1:, 5], np.pi/2)
    return tab


def initial(tab, epoch=T0):
    mass = STAR * tab[:, 0]
    state = np.zeros((2, len(mass), 2))
    for j in range(1, len(tab)):
        period, transit, h, k = tab[j, 1:5]
        ecc, omega = np.hypot(h, k), np.arctan2(k, h)
        a = (GM * mass[:j+1].sum() * (period / (2*np.pi))**2)**(1/3)
        f = 1.5*np.pi - omega
        sq = np.sqrt(1. - ecc**2)
        et = np.arctan2(sq*np.sin(f), ecc + np.cos(f))
        m = et - ecc*np.sin(et) + (epoch-transit) * (2*np.pi/period)
        e = m
        for _ in range(7):
            e -= (e - ecc*np.sin(e) - m) / (1. - ecc*np.cos(e))
        edot = (2*np.pi/period) / (1. - ecc*np.cos(e))
        vandr = a*np.array([[np.cos(e) - ecc, sq*np.sin(e)],
                            [-edot*np.sin(e), edot*sq*np.cos(e)]])
        c, s = np.cos(omega), np.sin(omega)
        jacobi = vandr @ np.array([[-c, -s], [s, -c]])
        state[:, j] = jacobi + np.average(state[:, :j], axis=1, weights=mass[:j])
    state -= np.average(state, axis=1, weights=mass)[:, None, :]
    return mass, state


def rhs(_, vec, mu):
    pos, vel = vec.reshape(2, 8, 2)
    dr = pos[None, :, :] - pos[:, None, :]
    rr = np.sum(dr**2, axis=2)
    np.fill_diagonal(rr, 1.)
    acc = np.sum(dr * (mu / (rr * np.sqrt(rr)))[:, :, None], axis=1)
    return np.concatenate([vel.ravel(), acc.ravel()])


def integrate(start, stop, tab, rtol=3e-12):
    mass, ini = initial(tab)
    grid = np.arange(start - .5, stop + .5, .01)
    sol = solve_ivp(rhs, (T0, grid[-1]), ini.ravel(), method="DOP853", args=(GM*mass,),
                    rtol=rtol, atol=rtol*1e-3, t_eval=grid)
    assert sol.success
    y = sol.y.T.reshape(len(grid), 2, 8, 2)
    np.savez_compressed(CACHE / "orbit.npz", t=grid, state=y)
    return grid, y


def tracks():
    with np.load(CACHE / "orbit.npz") as data:
        t, state = data["t"], data["state"]
    relative = state[:, :, 1:] - state[:, :, 0:1]
    return t, CubicHermiteSpline(t, relative[:, 0], relative[:, 1], axis=0)


def photometry():
    with fits.open(CACHE / "k2sc.fits", memmap=False) as ff:
        assert ff[0].header["OBJECT"] == "EPIC 200164267"
        assert ff[1].header["BJDREFI"] == 2454833
        assert abs(ff[1].header["TIMEDEL"]*86400 - 58.85) < .1
        table = ff[1].data
        values = {k: table[k].astype(float) for k in ["TIME", "SAP_FLUX", "SAP_QUALITY", "PDCSAP_FLUX",
            "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2", "POS_CORR1", "POS_CORR2", "CADENCENO"]}
    values["time"] = values["TIME"] + 4833.
    return values


def crossings(t, path):
    xyz = path(t)
    output = []
    records = np.loadtxt(CACHE / "times_obs_and_posterior.txt", delimiter=",")
    for j, name in enumerate(NAME):
        sample = records[records[:, 0] == j+1]
        ids = np.where((xyz[:-1, j, 0] > 0) & (xyz[1:, j, 0] <= 0) & (xyz[:-1, j, 1] > 0))[0]
        for k in ids:
            center = brentq(lambda tt: path(tt)[j, 0], t[k], t[k+1], xtol=2e-11)
            closest = sample[np.argmin(abs(sample[:, 4] - center))]
            rec = dict(planet=name, model=center, speed=path(center, 1)[j, 0], radius=path(center)[j, 1])
            if abs(closest[4] - center) < .15:
                obs, err, predicted, pe = closest[2:6]
                rec.update(observed=obs, sigma_obs_s=86400*err, published=predicted,
                           sigma_dyn_s=86400*pe, diff_published_s=(center-predicted)*86400,
                           diff_observed_s=(center-obs)*86400)
            output.append(rec)
    return pd.DataFrame(output)


def main():
    k = photometry()
    window = np.nanmin(k["time"]), np.nanmax(k["time"])
    print("K2 interval", window, flush=True)
    integrate(*window, elements())
    grid, path = tracks()
    tr = crossings(grid, path)
    tr.to_csv("transit_check.csv", index=False, float_format="%.13g")
    print(tr.groupby("planet").agg(crossings=("model", "size"), matched=("published", "count"),
        mean_s=("diff_published_s", "mean"), median_s=("diff_published_s", "median"),
        sd_s=("diff_published_s", "std"), obs_s=("diff_observed_s", "median")).round(2).to_string())


if __name__ == "__main__":
    main()
