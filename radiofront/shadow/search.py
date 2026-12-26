"""Measure shadows of known geometry and simulate dimming before taking medians."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.constants import c

HERE = Path(__file__).resolve().parent
TSUN = 4.925490947e-6  # Solar gravitational parameter divided by c^3, seconds.
TRIALS = 128


def geometry(p, ds=0):
    sini = p.SINI + ds * p.sini_sigma
    f = 4 * np.pi**2 * p.A1**3 / (TSUN * (p.PB * 86400) ** 2)
    total = np.sqrt((p.M2 * sini) ** 3 / f)
    q = p.M2 / (total - p.M2)
    a = p.A1 * total / (sini * p.M2)
    impact = a * np.sqrt(1 - sini**2)
    r = 0.245 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
    width = np.arccos(np.sqrt(1 - r * r) / sini) / (2 * np.pi)
    re = np.sqrt(4 * TSUN * p.M2 * a)
    km = c / 1000
    return {
        "star": p.star,
        "period_d": p.PB,
        "ecc": np.hypot(p.EPS1, p.EPS2),
        "companion": p.M2,
        "pulsar": total - p.M2,
        "separation_km": a * km,
        "impact_km": impact * km,
        "radius_km": r * a * km,
        "radius_ratio": r,
        "einstein_km": re * km,
        "impact_over_einstein": impact / re,
        "fraction_4pi": 0.5 * (1 - 1 / np.sqrt(1 + r * r)),
        "half_width": width,
        "transit_h": 2 * width * p.PB * 24,
    }


def phase(times, p):
    lon, lat = np.deg2rad([p.ELONG, p.ELAT])
    eps = np.deg2rad(23.439291111)
    v = np.array([np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)])
    n = np.array(
        [
            v[0],
            v[1] * np.cos(eps) - v[2] * np.sin(eps),
            v[1] * np.sin(eps) + v[2] * np.cos(eps),
        ]
    )
    t = Time(times, format="mjd", scale="utc").tdb
    correction = (
        n @ get_body_barycentric("earth", t, ephemeris="builtin").xyz.to_value("m")
    ) / c
    cycles = (t.mjd + correction / 86400 - p.TASC) / p.PB
    cycles -= cycles**2 * p.PBDOT / 2
    cycles -= p.A1 * np.sin(2 * np.pi * cycles) / (86400 * p.PB)
    return cycles


def bestgroups(data, p, opposite=False, dt=0, ds=0):
    width = geometry(p, ds)["half_width"]
    relative = (
        data.cycles.to_numpy() + dt / (86400 * p.PB) - (0.75 if opposite else 0.25)
    )
    orbit = np.rint(relative).astype(int)
    delta = relative - orbit
    radius = data.duration.to_numpy() / (86400 * p.PB * 2)
    overlap = (
        np.minimum(delta + radius, width) - np.maximum(delta - radius, -width)
    ).clip(min=0) / (2 * radius)
    target = {}
    for i in np.flatnonzero(overlap >= 0.8):
        if orbit[i] not in target or abs(delta[i]) < abs(delta[target[orbit[i]]]):
            target[orbit[i]] = i
    used = set(target)
    times = data.mjd.to_numpy()
    chosen = []
    for i in sorted(target.values()):
        gap = abs(times - times[i])
        possible = (
            (abs(delta) >= 3 * width)
            & (gap <= 730)
            & (radius <= 3 * radius[i])
            & (3 * radius >= radius[i])
        )
        refs = []
        for j in np.argsort(gap, kind="stable"):
            if (
                possible[j]
                and orbit[j] not in used
                and orbit[j] not in {orbit[k] for k in refs}
            ):
                refs.append(j)
            if len(refs) == 3:
                used.update(orbit[refs])
                chosen.append((i, *refs))
                break
    return np.array(chosen, int).reshape(-1, 4), delta, orbit, overlap


def tail(n):
    dist = np.array([1.0])
    for _ in range(n):
        dist = np.convolve(dist, np.full(4, 0.25))
    return np.cumsum(dist[::-1])[::-1]


def score(flux, ref):
    brighter = (ref > flux[..., None]).sum(axis=(-1, -2))
    p = tail(len(ref))[brighter]
    baseline = np.median(ref, axis=-1)
    if len(ref) and np.all(baseline > 0):
        ratio = np.median(flux / baseline, axis=-1)
    else:
        ratio = np.full(flux.shape[:-1], np.nan)
    test = (len(ref) >= 4) & (p <= 0.05 / 4) & (ratio >= 0) & (ratio <= 0.5)
    return brighter, p, ratio, test


def coherent(low, high):
    return low[-1] & high[-1] & (abs(low[-2] - high[-2]) <= 0.25)


def inject(group, rows, weights, d, noise):
    values = []
    for i, j in enumerate(group[:, 0]):
        flux, sigma = rows[j].T
        b = max(0.0, 1 - d * weights[j])
        x = b * flux + np.sqrt(1 - b * b) * sigma * noise[i]
        values.append(np.median(x, axis=1))
    return np.array(values).T


def run():
    models = pd.read_csv(HERE / "elements.csv")
    integrations = pd.read_csv(HERE / "integrations.csv.gz")
    with np.load(HERE / "channels.npz") as f:
        raw = f["flux_sigma"]
    geometry_rows, match_rows, results, checks, recovery = [], [], [], [], []
    rng = np.random.default_rng(68102)
    for p in models.itertuples():
        geometry_rows.append(geometry(p))
        original = integrations[integrations.star == p.star].sort_values("mjd").copy()
        original["cycles"] = phase(original.mjd.to_numpy(), p)
        primary = []
        for tag, opp, dt, ds in [
            ("primary", False, 0, 0),
            ("inferior", True, 0, 0),
            ("earlier", False, -30, 0),
            ("later", False, 30, 0),
            ("lower_sin", False, 0, -1),
            ("higher_sin", False, 0, 1),
        ]:
            scores = []
            for band, all_rows in original.groupby("high"):
                samples = []
                valid = []
                for idx, row in all_rows.iterrows():
                    subset = raw[row.start : row.start + row["count"]]
                    good = subset[np.isfinite(subset).all(axis=1) & (subset[:, 1] > 0)]
                    if row.duration >= 180 and len(good) >= max(
                        5, all_rows["count"].median() / 2
                    ):
                        valid.append(idx)
                        samples.append(good)
                data = all_rows.loc[valid]
                flux = np.array([np.median(x[:, 0]) for x in samples])
                group, delta, orbit, w = bestgroups(data, p, opp, dt, ds)
                idx = group[:, 0]
                ref = flux[group[:, 1:]]
                s = score(flux[idx], ref)
                scores.append(s)
                row = {
                    "star": p.star,
                    "case": tag,
                    "high": band,
                    "used": len(samples),
                    "groups": len(group),
                    "brighter": s[0],
                    "p": s[1],
                    "ratio": s[2],
                    "band_pass": int(s[3]),
                }
                if tag in ("primary", "inferior"):
                    results.append(row)
                    for n, indices in enumerate(group):
                        for k, j in enumerate(indices):
                            a = data.iloc[j]
                            match_rows.append(
                                {
                                    "star": p.star,
                                    "case": tag,
                                    "high": band,
                                    "group": n,
                                    "role": "target" if not k else "reference",
                                    "index": data.index[j],
                                    "orbit": orbit[j],
                                    "offset": delta[j],
                                    "mjd": a.mjd,
                                    "overlap": w[j],
                                    "median_mjy": flux[j],
                                }
                            )
                else:
                    checks.append(row)
                if tag == "primary":
                    noise = [rng.normal(size=(TRIALS, len(samples[j]))) for j in idx]
                    primary.append((group, samples, w, noise, ref))
            if tag == "primary":
                on = bool(coherent(*scores))
            if tag == "inferior":
                veto = bool(coherent(*scores))
        print(p.star, "pass", on and not veto)
        for low, high in [
            (0.25, 0.25),
            (0.5, 0.5),
            (0.75, 0.75),
            (0.9, 0.9),
            (0.9, 0.25),
        ]:
            tests = []
            for d, (group, samples, w, noise, ref) in zip((low, high), primary):
                simulated = inject(group, samples, w, d, noise)
                tests.append(score(simulated, ref))
            joint = coherent(*tests) & (not veto)
            recovery.append(
                {
                    "star": p.star,
                    "loss_low": low,
                    "loss_high": high,
                    "trials": TRIALS,
                    "low_pass": tests[0][-1].sum(),
                    "high_pass": tests[1][-1].sum(),
                    "both": joint.sum(),
                }
            )
    for name, rows in [
        ("geometry", geometry_rows),
        ("matches", match_rows),
        ("results", results),
        ("sensitivity", checks),
        ("recovery", recovery),
    ]:
        df = pd.DataFrame(rows)
        df.to_csv(HERE / (name + ".csv"), index=False, float_format="%.11g")
        if name in ("geometry", "results", "recovery"):
            print(df.to_string(index=False))


if __name__ == "__main__":
    run()
