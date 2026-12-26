"""Rank profile mismatches relative to neighboring integrations in each session."""

import numpy as np
import pandas as pd

from signal_model import FACTORS, HERE, SEED, read


def sessions(visits, orbit, p, band, shift=0, time_offset=0):
    idx = np.flatnonzero(visits.band.to_numpy() == band)
    t = visits.mjd.to_numpy()
    duration = visits.duration.to_numpy()
    phase = orbit - shift + time_offset / p["seconds"]
    delta = (phase % 0.5 - 0.25) * p["seconds"]
    groups = np.split(idx, np.flatnonzero(np.diff(t[idx]) > 0.2) + 1)
    pairs = []
    for group in groups:
        if len(group) < 3:
            continue
        j = group[np.argmin(np.abs(delta[group]))]
        if abs(delta[j]) > duration[j] / 2:
            continue
        pairs.append((j, group[group != j], int((phase[j] % 1) > 0.5)))
    return pairs


def score(values, groups):
    values = np.atleast_2d(values)
    rank = np.zeros(len(values), int)
    dist = np.ones(1)
    changes = []
    if not groups:
        return (
            rank,
            np.full(len(values), np.nan),
            np.ones(len(values)),
            np.full(len(values), np.nan),
        )
    for j, refs, _ in groups:
        choices = len(refs) + 1
        dist = np.convolve(dist, np.ones(choices) / choices)
        rank += np.sum(values[:, j, None] > values[:, refs], axis=1)
        changes.append(values[:, j] - np.median(values[:, refs], axis=1))
    p = np.cumsum(dist[::-1])[::-1][rank]
    return rank, rank / (len(dist) - 1), p, np.median(changes, axis=0)


def decision(measures, groups):
    results = {name: score(measures, pairs) for name, pairs in groups.items()}
    _, fraction, p, contrast = results["primary"]
    ok = (
        (p <= 0.01)
        & (contrast > 0)
        & (fraction > results["eighth"][1])
        & (fraction > results["quarter"][1])
    )
    return results, ok


def perturbed(raw, indices, energy, noise):
    values = []
    for j, rows in enumerate(indices):
        gof, snr = raw[rows].T
        a = np.abs(snr) * np.sqrt(energy[:, j, None])
        v = gof + (a * a + 2 * a * noise[:, rows]) / (2048 - 3)
        scale = 10.0 ** (2 - np.floor(np.log10(np.maximum(np.abs(v), 1.0e-12))))
        values.append(np.median(np.rint(v * scale) / scale, axis=1))
    return np.stack(values, axis=1)


def run():
    visits, raw, _, p = read()
    with np.load(HERE.parent / "scratch" / "orbital_echo.npz") as data:
        orbit = data["cycles"]
        energy = data["energy"]
        gain = data["gain"]
        offsets = data["offsets"]
    rng = np.random.default_rng(SEED)
    np.testing.assert_array_equal(offsets, rng.random(offsets.shape))
    noise = rng.normal(size=(len(energy), len(raw)))
    indices = [np.arange(row.start, row.start + row.n) for row in visits.itertuples()]
    stats = np.array([np.median(raw[rows], axis=0) for rows in indices])
    byband = []
    rows = []
    label = np.full(len(visits), "other", dtype="U10")
    for band in [0, 1]:
        primary = sessions(visits, orbit, p, band)
        for j, refs, _ in primary:
            label[j] = "target"
            label[refs] = "reference"
        groups = {
            "primary": primary,
            "eighth": sessions(visits, orbit, p, band, shift=0.125),
            "quarter": sessions(visits, orbit, p, band, shift=0.25),
            "early": sessions(visits, orbit, p, band, time_offset=-30),
            "late": sessions(visits, orbit, p, band, time_offset=30),
            "superior": [pair for pair in primary if pair[-1] == 0],
            "inferior": [pair for pair in primary if pair[-1] == 1],
        }
        byband.append(groups)
        results, ok = decision(stats[:, 0], groups)
        print("band", band, "primary pass", ok[0])
        for name, (rank, fraction, tail, change) in results.items():
            snr = score(stats[:, 1], groups[name])
            rows.append(
                {
                    "band": band,
                    "clock": name,
                    "sessions": len(groups[name]),
                    "wins": rank[0],
                    "comparisons": sum(len(z[1]) for z in groups[name]),
                    "fraction": fraction[0],
                    "p": tail[0],
                    "median_change": change[0],
                    "snr_fraction": snr[1][0],
                    "snr_p": snr[2][0],
                }
            )
    visits["phase"] = orbit % 1
    visits["delta_seconds"] = (orbit % 0.5 - 0.25) * p["seconds"]
    visits["role"] = label
    visits["median_chi"] = stats[:, 0]
    visits["median_snr"] = stats[:, 1]
    visits["mean_power"] = gain.mean(axis=0)
    visits["median_power"] = np.median(gain, axis=0)
    visits["median_resid_f1"] = np.median(energy[:, 1, :], axis=0)
    print(
        visits.groupby(["band", "role"])[
            ["median_chi", "median_snr", "mean_power", "median_power"]
        ].median()
    )
    recover = []
    byincl = []
    for a, f in enumerate([*FACTORS, 30]):
        key = {"flux_ratio": f, "delayed": int(a == len(FACTORS))}
        simulated = perturbed(raw, indices, energy[:, a], noise)
        passed = [decision(simulated, groups)[1] for groups in byband]
        joint = passed[0] & passed[1]
        recover.append(
            {
                **key,
                "trials": len(joint),
                "low": passed[0].sum(),
                "high": passed[1].sum(),
                "both": joint.sum(),
            }
        )
        for i, v in enumerate(joint.reshape(-1, 8)):
            byincl.append({**key, "index": i, "both": v.sum()})
    for name, table in [
        ("visits", visits),
        ("results", pd.DataFrame(rows)),
        ("recovery", pd.DataFrame(recover)),
        ("inclinations", pd.DataFrame(byincl)),
    ]:
        table.to_csv(HERE / (name + ".csv"), index=False, float_format="%.12g")
        if name in ("results", "recovery"):
            print(table.to_string(index=False))


if __name__ == "__main__":
    run()
