"""Three-dimensional visibility of directed planet-to-planet beams.

The planar integration determines orbital phase. Geometric draws are
sensitivity scenarios and do not replace a fit to a full dynamical posterior.
"""
from itertools import combinations
import numpy as np
import pandas as pd

from orbit import AU_C, NAME, RSUN, STAR, elements, photometry, tracks
from sources import CACHE

SEED = 192017
DRAWS = 192
INJECT = 12
HALF_ANGLE = .5
DT = 58.85 / 86400.
# Marginal 1-sigma values for (e cos omega, e sin omega) in Agol et al.
SIG_H = np.array([.00332, .00232, .00186, .00149, .00130, .00112, .00077])
SIG_K = np.array([.00244, .00171, .00112, .00087, .00087, .00070, .00044])
PAIRS = list(combinations(range(7), 2))
DIRECTIONS = [(a, b) for i, j in PAIRS for a, b in [(i, j), (j, i)]]
LABELS = [NAME[i] + ">" + NAME[j] for i, j in DIRECTIONS]
MODES = ["main", "narrow", "wide", "blocked", "occult", "tilted", "flipped", "nominal"]


def times():
    q = photometry()
    t = q["time"]
    cad = q["CADENCENO"]
    assert np.all(np.diff(cad) == 1)
    good = np.isfinite(t)
    # Interpolation here is only for orbital geometry across spacecraft gaps.
    # No measured flux or quality value is interpolated.
    return np.interp(cad, cad[good], t[good])


def scenarios(seed=SEED):
    rng = np.random.default_rng(seed)
    chain = np.loadtxt(CACHE / "data_T1_photdyn_chain_noprior_short.txt")
    assert chain.shape == (10000, 19)
    tr = pd.read_csv("transit_check.csv")
    model = tr.groupby("planet").agg(r=("radius", "median"), error=("sigma_dyn_s", "median"),
                                   offset=("diff_published_s", "median")).loc[list(NAME)]
    draw = chain[rng.choice(len(chain), DRAWS, replace=False)]
    # Append a nominal geometry with identical nodes and no random deviations.
    values = np.vstack([draw, np.median(chain, axis=0)])
    rstar = RSUN * (STAR / values[:, 14])**(1/3)
    radii = rstar[:, None] * values[:, :7]
    cosi = rstar[:, None] * values[:, 7:14] / model.r.to_numpy()
    def gaussian():
        return np.vstack([rng.normal(size=(DRAWS, 7)), np.zeros(7)])
    sign = np.vstack([rng.choice([-1., 1.], size=(DRAWS, 7)), np.ones(7)])
    # Stratify integration phases over one exposure, randomizing assignment
    # to the geometries so there is no preferred sub-cadence phase.
    sub = np.r_[((rng.permutation(DRAWS) + .5)/DRAWS - .5) * DT, 0.]
    dt = (model.offset.to_numpy() + gaussian()*model.error.to_numpy()) / 86400.
    return dict(radius=radii, rstar=rstar, cosi=cosi, sign=sign,
                node=np.radians(.1)*gaussian(), dt=dt + sub[:, None],
                dh=gaussian()*SIG_H, dk=gaussian()*SIG_K, rtr=model.r.to_numpy(),
                period=elements()[1:, 1])


def perturbed(xz, velocity, planet, s):
    # First-order eccentricity derivatives of the sky and line-of-sight
    # coordinates at fixed transit phase. At conjunction dx/dh = dx/dk = 0.
    x, z = xz[:, planet].T
    vx, vz = velocity[:, planet].T
    r = np.hypot(x, z)
    c, u = -x/r, -z/r
    c2, s2 = c*c - u*u, 2*c*u
    h, k = s["dh"][:, planet, None], s["dk"][:, planet, None]
    dx = -r*(h*(-2*u + .5*(c2-3)) + k*.5*s2)
    dz = -r*(h*(2*c + .5*s2) - k*.5*(c2+3))
    # Fit times already reference observed transits. Zero the additional
    # light-time correction at transit to avoid applying it twice.
    dt = s["dt"][:, planet, None] + (z - s["rtr"][planet])*AU_C
    return x + dx + vx*dt, z + dz + vz*dt


def project(p, j, s, option):
    x, z = p
    cosi = s["cosi"][:, j, None]
    node = s["node"][:, j, None]
    if option == "tilted":
        node = 3.*node
    elif option == "flipped":
        cosi = cosi*s["sign"][:, j, None]
    sn, cs = np.sin(node), np.cos(node)
    return x*cs-z*cosi*sn, x*sn+z*cosi*cs, z*np.sqrt(1.-cosi**2)


def windows(mask, gap=90):
    # Merge nearby pieces, including ingress and egress of a single crossing.
    idx = np.flatnonzero(mask)
    if not len(idx):
        return []
    return np.split(idx, np.flatnonzero(np.diff(idx) > gap)+1)


def generate():
    t = times()
    _, path = tracks()
    xz, vel = path(t), path(t, 1)
    assert np.isfinite(xz).all()
    s = scenarios()
    # Keep the simulated true orientations separate from the fitted weights.
    inject = {k: v[:INJECT] if len(v) == DRAWS+1 else v
              for k, v in scenarios(SEED + 157).items()}
    # Mask all stellar-disk crossings, including secondary eclipses, and a
    # conservative margin for radii, impact parameters and timing uncertainty.
    safe = np.min(np.abs(xz[:, :, 0]), axis=1) > 1.35*s["rstar"][-1]
    result = {key: np.zeros((42, len(t)), dtype=np.uint8) for key in MODES}
    draws = np.zeros((INJECT, 42, (len(t)+7)//8), dtype=np.uint8)
    windows_out = []
    summary = []
    for no, (i, j) in enumerate(PAIRS):
        # A generous prefilter in projected longitude reduces computation.
        scale = np.linalg.norm(xz[:, i], axis=1) + np.linalg.norm(xz[:, j], axis=1)
        ratio = np.abs(xz[:, i, 0]-xz[:, j, 0])/scale
        idx = np.flatnonzero(ratio < .065)
        visibility = np.zeros((INJECT, 2, len(t)), dtype=bool)
        for start in range(0, len(idx), 1536):
            sub = idx[start:start+1536]
            true = [project(perturbed(xz[sub], vel[sub], k, inject), k, inject, "main")
                    for k in (i, j)]
            sep = np.hypot(true[0][0]-true[1][0], true[0][1]-true[1][1])
            depth = true[1][2]-true[0][2]
            in_beam = sep <= np.abs(depth)*np.tan(np.radians(HALF_ANGLE))
            for parity, fore in enumerate([j, i]):
                order = (depth > 0) if parity == 0 else (depth < 0)
                visibility[:, parity, sub] = in_beam & order & (sep > inject["radius"][:, fore, None])
            a, b = [perturbed(xz[sub], vel[sub], k, s) for k in (i, j)]
            for option in ("main", "tilted", "flipped"):
                ax, ay, az = project(a, i, s, option)
                bx, by, bz = project(b, j, s, option)
                rho = np.hypot(ax-bx, ay-by)
                delta = bz - az
                cone = np.abs(delta) * np.tan(np.radians(HALF_ANGLE))
                for parity, (rear, fore) in enumerate([(i, j), (j, i)]):
                    di = 2*no+parity
                    order = (delta > 0) if parity == 0 else (delta < 0)
                    radius = s["radius"][:, fore, None]
                    clear = (rho > radius) & order
                    visible = clear & (rho <= cone)
                    result[option][di, sub] = visible[:-1].sum(axis=0)
                    if option != "main":
                        continue
                    result["nominal"][di, sub] = DRAWS*visible[-1].astype(np.uint8)
                    result["blocked"][di, sub] = ((rho[:-1] <= radius[:-1]) & order[:-1] &
                                                  (rho[:-1] <= cone[:-1])).sum(axis=0)
                    occult = order & (rho <= radius + s["radius"][:, rear, None])
                    result["occult"][di, sub] = occult[:-1].sum(axis=0)
                    for key, angle in [("narrow", .25), ("wide", 1.)]:
                        limit = np.abs(delta[:-1]) * np.tan(np.radians(angle))
                        result[key][di, sub] = (clear[:-1] & (rho[:-1] <= limit)).sum(axis=0)
        draws[:, 2*no:2*no+2] = np.packbits(visibility, axis=-1)
        for di in (2*no, 2*no+1):
            # A broad safety margin around the prefilter edge should be empty.
            boundary = (ratio > .058) & (ratio < .065)
            assert not result["wide"][di, boundary].any()
            p = result["main"][di] / DRAWS
            occ = result["occult"][di] / DRAWS
            blocked = result["blocked"][di] / DRAWS
            for event in windows(p >= .10):
                sl = slice(event[0], event[-1]+1)
                best = event[np.argmax(p[event])]
                windows_out.append(dict(direction=LABELS[di], start=t[event[0]], stop=t[event[-1]],
                    peak=t[best], max_weight=p[best], equivalent_min=p[sl].sum()*DT*1440,
                    occult_max=occ[sl].max(), blocked_max=blocked[sl].max(),
                    star_clear_min=(p[sl]*safe[sl]).sum()*DT*1440))
            summary.append(dict(direction=LABELS[di], candidate_cadences=len(idx),
                    max_weight=p.max(), visible_hours=p.sum()*DT*24,
                    occult_hours=occ.sum()*DT*24, center_hidden_hours=blocked.sum()*DT*24,
                    clear_of_star_hours=p[safe].sum()*DT*24))
        print(no+1, NAME[i]+NAME[j], len(idx), "candidate centers", flush=True)
    np.savez_compressed(CACHE / "geometry.npz", t=t, safe=safe, **result)
    np.savez_compressed(CACHE / "injection_masks.npz", visible=draws)
    report = pd.DataFrame(summary)
    w = pd.DataFrame(windows_out)
    report.to_csv("geometry.csv", index=False, float_format="%.10g")
    w.to_csv("windows.csv", index=False, float_format="%.13g")
    print("Sky windows before quality cuts", len(w), "stellar mask fraction", round(1.-safe.mean(), 4))
    print(report.sum(numeric_only=True).round(2).to_string())


if __name__ == "__main__":
    generate()
