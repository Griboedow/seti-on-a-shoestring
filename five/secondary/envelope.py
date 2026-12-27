"""Centroid limits for passive dust near HD 202410 B, from the study directory."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.constants import c, h, k_B
from astropy.io import fits
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "companion"
TWINS = OLD.parent / "twins"
WISE = "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/"
CALSPEC = "https://ssb.stsci.edu/cdbs/calspec/"
C2 = h.value*c.value/k_B.value*1.e6  # microns K
SIZES = (.03, .1, .3, 1., 3., 10.)  # microns
ARCSEC = 180 * 3600 / np.pi


def fetch(url, name):
    """Reuse the response files used in the original grey-grain calculation."""
    path = HERE / "scratch" / name
    path.parent.mkdir(exist_ok=True)
    expected = json.loads((OLD / "inputs.json").read_text())[name]
    if not path.exists():
        r = requests.get(url+name, timeout=60)
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest() != expected:
            raise ValueError(f"Unrecognized response from {url+name}")
        path.write_bytes(r.content)
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Unexpected digest for {path}")
    return path


def calibration():
    spec = fits.getdata(fetch(CALSPEC, "alpha_lyr_stis_011.fits"))
    aa = spec["WAVELENGTH"].astype(float)
    vega = spec["FLUX"].astype(float)*aa**2/(c.value*1.e10)*1.e23
    wavelength, r3, _ = np.loadtxt(fetch(WISE, "RSR-W3.txt")).T
    w4, r4, _ = np.loadtxt(fetch(WISE, "RSR-W4.txt")).T
    np.testing.assert_array_equal(wavelength, w4)
    # Trapezoidal weights for photon counts per unit frequency density.
    weights = np.array([r3, r4]) / wavelength * np.gradient(wavelength)
    weights[:, [0, -1]] *= .5
    norm = weights @ np.interp(wavelength, aa*1.e-4, vega)
    return wavelength, weights / norm[:, None]


def observation():
    phot = pd.read_csv(TWINS / "allwise.csv").set_index("id")
    a, b = 6790307049748417792, 6790307118467895040
    excess = pd.read_csv(TWINS / "targets.csv").set_index("id").loc[b, "excess"]
    star = 10**(-.4*(phot.loc[b, "W3mag"]+excess))
    ratio = pd.read_csv(OLD / "robust.csv").iloc[0].star
    extra = ratio*10**(-.4*phot.loc[a, "W3mag"]) - star
    cap = 10**(-.4*phot.loc[b, "W4mag"])
    pos = pd.read_csv(OLD / "positions.csv").set_index("epoch")
    shift = pos.loc[2030, ["east_arcsec", "north_arcsec"]].to_numpy()
    location = pd.read_csv(OLD / "profile.csv").iloc[0]
    offset = np.hypot(*(shift-location[["east", "north"]].to_numpy(dtype=float)))
    print("Stationary sky, centered and best W3 location (arcsec)", np.hypot(*shift), offset)
    print("W3 excess divided by photosphere", extra/star)
    return star, extra, cap, np.hypot(*shift)


def radiance(w, t):
    """B_nu in Jy/sr, wavelength in microns."""
    return 2*h.value*c.value*1.e44 / (w**3*np.expm1(C2/(w*t)))


def integrated_q(t, size, beta):
    """Integral of Q B_nu in thermal units where a blackbody gives T^4."""
    if not beta:
        return t**4
    switch = C2 / (2*np.pi*size*t)
    # Dimensionless frequency x = h nu / kT. The low-frequency branch
    # carries (x/switch)^beta. Integrate both sides of the break separately.
    x = np.arange(60001)*.001
    y = np.zeros_like(x)
    y[1:] = x[1:]**3 / np.expm1(x[1:])
    low = cumulative_trapezoid(y*x**beta, x, initial=0)
    high = cumulative_trapezoid(y[::-1], -x[::-1], initial=0)[::-1]
    return (np.interp(switch, x, low)/switch**beta +
            np.interp(switch, x, high)) * (15/np.pi**4) * t**4


def grid(step, wave, weights, refine=False):
    targets = np.arange(40, 1501, step).astype(float)
    if refine:
        # The outer-flux statistic has a hard radius cut between grid points.
        targets = np.union1d(targets, np.arange(400, 1101) / 10)
    t = np.r_[targets, [3000., 3400., 4000.]]
    black = radiance(wave[None, :], t[:, None])
    models = [(0, 0.)] + [(beta, size) for beta in (1, 2) for size in SIZES]
    results = []
    for beta, size in models:
        response = np.minimum(1., (2*np.pi*size / wave)**beta)
        f3, f4 = (weights * response) @ black.T
        flux = radiance(12.8, t)*min(1., (2*np.pi*size/12.8)**beta)
        power = integrated_q(t, size, beta)
        results.append(pd.DataFrame(dict(beta=beta, size=size, T_K=t, w3=f3, w4=f4,
                                         flux=flux, power=power)))
    return pd.concat(results, ignore_index=True)


def components(g, obs, ts, scale, allowance):
    """Each row supplies the entire specified excess in W3 on its own."""
    star, extra, cap, shift = obs
    s = g[g.T_K == ts].set_index(["beta", "size"])
    bb = s.loc[(0, 0.)]
    dust = g[g.T_K <= 1500].copy()
    solid = star/bb.w3
    area = extra*scale/dust.w3  # projected solid angle summed over grains
    heating = s.power.reindex(pd.MultiIndex.from_frame(dust[["beta", "size"]])).to_numpy()
    dust["arcsec"] = ARCSEC * np.sqrt(solid/np.pi)/2 * np.sqrt(heating/dust.power)
    dust["luminosity"] = area/solid * dust.power/ts**4
    dust["total4"] = (solid*bb.w4 + area*dust.w4)/(cap*allowance)
    dust["mJy"] = 1000*area*dust.flux
    dust["outer"] = (dust.arcsec >= shift).astype(float)
    return dust.reset_index(drop=True), ARCSEC*np.sqrt(solid/np.pi)


def maximize(d, fraction, target):
    """Weights are fractions of the extra 12.8 micron flux, not W3."""
    f = d.mJy.to_numpy()
    costs = np.vstack((d.luminosity/fraction-1, d.total4-1))/f
    gain = {"offset": d.arcsec.to_numpy(), "outer": d.outer.to_numpy(),
            "inverse": 1/f}[target]
    fit = linprog(-gain, A_ub=costs, b_ub=[0, 0], A_eq=np.ones((1, len(f))),
                  b_eq=[1], bounds=(0, None), method="highs",
                  options={"dual_feasibility_tolerance": 1e-9,
                           "primal_feasibility_tolerance": 1e-9})
    if not fit.success:
        raise ArithmeticError(fit.message)
    # Every feasible mixture is bounded by the largest corrected component.
    penalty = -fit.ineqlin.marginals
    upper = np.max(gain - penalty @ costs)
    assert min(penalty) >= -1e-10 and abs(upper + fit.fun) < 1e-6
    support = np.flatnonzero(fit.x > 0)
    mix = d.iloc[support].copy()
    mix["weight12"] = fit.x[support]
    mix["weight3"] = mix.weight12 / mix.mJy
    mix.weight3 /= mix.weight3.sum()
    # Independent reconstruction in W3 weights.
    assert mix.weight3 @ mix.total4 <= 1+1e-7
    assert mix.weight3 @ mix.luminosity <= fraction+1e-7
    w = mix.weight3 * mix.mJy
    value = {"offset": w @ mix.arcsec / w.sum(), "outer": w @ mix.outer / w.sum(),
             "inverse": 1/w.sum()}[target]
    assert abs(value + fit.fun) < 1e-6
    return value, mix


def run():
    obs, response = observation(), calibration()
    cases = [("base", 3400, 1, 1, .1), ("cool", 3000, 1, 1, .1),
             ("hot", 4000, 1, 1, .1), ("half", 3400, .5, 1, .1),
             ("loose4", 3400, 1, 2, .1), ("full", 3400, 1, 1, 1),
             # Exploratory joint sensitivity after the separate stress runs.
             ("combined", 4000, .5, 2, .1)]
    results, examples = [], []
    for step in (2, 1, .1):
        g = grid(max(step, 1), *response, refine=step < 1)
        for tag, ts, scale, allowance, fraction in cases:
            if step < 1 and tag not in ("base", "combined"):
                continue
            all_grains, radius = components(g, obs, ts, scale, allowance)
            if tag in ("base", "hot", "cool") and step >= 1:
                old = pd.read_csv(OLD / "thermal.csv")
                ref = old[(old.star_K == ts) & (old.extra_K % step == 0)].set_index("extra_K")
                single = all_grains[all_grains.beta == 0].set_index("T_K").loc[ref.index]
                np.testing.assert_allclose(single.mJy, ref.extra_mJy_12p8, rtol=2e-6)
                np.testing.assert_allclose(single.total4, ref.w4_model_over_limit, rtol=2e-6)
            for family in range(3):
                if step < 1 and family != 2:
                    continue
                d = all_grains[all_grains.beta <= family]
                offset, mix = maximize(d, fraction, "offset")
                outside, far = maximize(d, fraction, "outer")
                inverse, faint = maximize(d, fraction, "inverse")
                if step == 2 and tag == "base":
                    for label, m in [("offset", mix), ("outer", far), ("faint", faint)]:
                        if label != "outer" or outside > 0:
                            examples.append(m.assign(case=tag, family=family, objective=label))
                if step < 1:
                    examples.append(mix.assign(case=tag, family=family, objective="fine_offset"))
                    examples.append(far.assign(case=tag, family=family, objective="fine_outer"))
                pure = d[(d.total4 <= 1) & (d.luminosity <= fraction)]
                assert offset + 1e-7 >= pure.arcsec.max()
                assert 1/inverse <= pure.mJy.min()+1e-7
                # Equal flux on opposite sides in every ring.
                ring = np.r_[mix.arcsec, -mix.arcsec] @ np.tile(mix.weight12/2, 2)
                assert abs(ring) < 1e-10
                results.append(dict(case=tag, step=step, family=family, star_K=ts,
                                    theta_mas=1000*radius, pure_arcsec=pure.arcsec.max(),
                                    offset_arcsec=offset, outer_fraction=outside,
                                    min_mJy=1/inverse, margin_arcsec=obs[3]-offset,
                                    separated=obs[3]-offset >= .15))
    table = pd.DataFrame(results)
    table.to_csv(HERE / "limits.csv", index=False, float_format="%.10g")
    keep = "case family objective beta size T_K weight3 weight12 arcsec mJy luminosity total4".split()
    pd.concat(examples)[keep].to_csv(HERE / "mixtures.csv", index=False, float_format="%.10g")
    print(table.round(5).to_string(index=False))
    geometry(table)


def geometry(table):
    """Overlay the forecasts on the old profiled W3 cost without refitting it."""
    pos = pd.read_csv(OLD / "positions.csv").set_index("epoch")
    e, n = pos.loc[2030, ["east_arcsec", "north_arcsec"]].to_numpy()
    with np.load(OLD / "profile.npz") as sky:
        x, y, cost = (sky[k] for k in ("xx", "yy", "loss"))
    reference = cost[(x == 0) & (y == 0)].item()
    near = np.hypot(x-e, y-n)
    print("Closest offset with W3 cost no greater than at B", near[cost <= reference].min())
    print("Smallest W3 cost inside nominal acceptance circle",
          cost[near <= table.iloc[2].offset_arcsec+.15].min())
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.7),
                               gridspec_kw={"width_ratios": [1, 1.15]})
    navy, blue, rust = "#1c3246", "#04796d", "#b4411e"
    lines = a.contour(x, y, cost, levels=[1, 2, 4, 8, 12], colors="#879bac", linewidths=1)
    a.clabel(lines, fmt="%d", fontsize=9, manual=[(-.49, .5), (-.2, .5),
                                                (.17, .5), (.72, .5), (1.17, .5)])
    a.scatter([0], [0], color=navy, s=35)
    label = dict(fc="white", ec="none", alpha=.92, pad=.8)
    a.text(.03, .17, "B in 2010", color=navy, ha="center", bbox=label)
    j = np.argmin(cost)
    a.scatter([x.flat[j]], [y.flat[j]], marker="x", s=60, color=rust)
    a.text(-.58, -.72, "W3 best fit", color=rust, bbox=label)
    a.annotate("", (e, n), (0, 0), arrowprops={"arrowstyle": "->", "color": navy})
    a.add_patch(Circle((e, n), table.iloc[2].offset_arcsec,
                       facecolor="#c5e8e2", edgecolor=blue, alpha=.9))
    a.scatter([e], [n], color=blue, s=24, zorder=5)
    a.text(e, n-.56, "B in 2030", ha="center", color=blue, bbox=label)
    a.set(xlim=(2.25, -1.6), ylim=(-2.2, 1.35), aspect="equal",
          xlabel="East of 2010 position (arcsec)", ylabel="North (arcsec)")
    a.set_title("2010 W3 fit cost and nominal dust limit", pad=11, fontsize=11, color=navy)
    main = table[(table.step == 1) & (table.family == 2)]
    labels = ["Nominal", "Cooler star", "Hotter star", "Half excess",
              "Twice W4 limit", "All stellar power", "Combined*"]
    b.axvspan(np.hypot(e,n)-.15, np.hypot(e,n)+.15, color="#e1e9ee")
    b.axvline(np.hypot(e,n), color=navy, ls="--", lw=1.5)
    b.barh(labels, main.offset_arcsec, height=.54, color=[blue]*6+[rust])
    for i, v in enumerate(main.offset_arcsec):
        if i == 6:
            b.text(v-.025, i, f"{v:.3f}", va="center", ha="right", color="white")
        else:
            b.text(v+.025, i, f"{v:.3f}", va="center", color=navy)
    b.set(xlim=(0, 1.52), xlabel="Maximum 12.8 µm centroid offset (arcsec)")
    b.invert_yaxis()
    b.set_title("If the excess is persistent and powered by B", pad=11, fontsize=11, color=navy)
    fig.subplots_adjust(left=.07, right=.985, bottom=.22, top=.91, wspace=.43)
    fig.text(.5, .052, "Shading marks the stationary prediction ± 0.15″.    "
             "* Hotter star, half excess and twice the W4 limit.", ha="center", color=navy, fontsize=9)
    fig.savefig(HERE / "forecast.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
