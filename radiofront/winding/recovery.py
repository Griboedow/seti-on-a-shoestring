"""Rescan complete profiles after inserting polarization tracks into real bright windows."""

import sys

import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation

from inputs import HERE, centered, load, normalize
from search import scan

CASES = ["full", "mix75", "mix50", "dispersive", "dipole"]
DRAWS = 64


def rotate(p, cs, sn):
    x, y, z = p.transpose(2, 0, 1)
    return np.stack((cs * x - sn * y, sn * x + cs * y, z), axis=-1)


def experiment(rng, x, frequencies):
    # The axis is placed in the Q,V plane before each channel's foreground rotation.
    h = rng.uniform(-0.55, 0.55)
    az = rng.uniform(-0.65, 0.65)
    a = np.array([np.sqrt(1 - az**2), 0.0, az])
    b = np.array([0.0, 1.0, 0.0])
    c = np.cross(a, b)
    phi = rng.uniform(0, 2 * np.pi)
    foreground = rng.uniform(0, 2 * np.pi, (len(frequencies), 1))
    cs, sn = np.cos(foreground), np.sin(foreground)

    def wave(factor):
        phase = phi + 2 * np.pi * (factor[:, None] * x)[..., None]
        w = h * a + np.sqrt(1 - h * h) * (np.cos(phase) * b + np.sin(phase) * c)
        return rotate(w, cs, sn)

    regular = wave(np.ones_like(frequencies))
    dispersive = wave((1284 / frequencies) ** 2)
    alpha = np.deg2rad(rng.uniform(10, 90))
    beta = np.deg2rad(
        rng.choice([-1, 1]) * np.exp(rng.uniform(np.log(0.01), np.log(2)))
    )
    zeta = alpha + beta
    lon = (x - 0.5) * (len(x) - 1) * 2 * np.pi / 1024
    pa = np.arctan2(
        np.sin(alpha) * np.sin(lon),
        np.sin(zeta) * np.cos(alpha) - np.cos(zeta) * np.sin(alpha) * np.cos(lon),
    )
    linear = np.stack([np.cos(2 * pa), np.sin(2 * pa), np.zeros_like(pa)], axis=1)
    converted = Rotation.random(random_state=rng).apply(linear)
    dipole = rotate(np.broadcast_to(converted, regular.shape), cs, sn)
    return regular, dispersive, dipole


def source_trials(index, raw, freq, weights, start, period):
    rng = np.random.default_rng([77251, index])
    y, noise = centered(raw, weights)
    u, ok = normalize(y, noise)
    sky = [
        channel[abs(channel[:, 0]) <= 3 * s, 1:]
        for channel, s in zip(y, noise[:, 0], strict=True)
    ]
    where = (start + np.arange(period + 1)) % len(u[0])
    new = y[:, where].copy()
    amp = np.sqrt(
        np.maximum(
            np.sum(new[:, :, 1:] ** 2, axis=-1)
            - np.sum(noise[:, 1:] ** 2, axis=1)[:, None],
            0,
        )
    )
    native = u[:, where].copy()
    t = np.linspace(0, 1, period + 1)
    for trial in range(DRAWS):
        regular, dispersive, dipole = experiment(rng, t, freq)
        err = np.array(
            [channel[rng.integers(len(channel), size=len(t))] for channel in sky]
        )
        for case, direction in enumerate(
            [
                regular,
                0.75 * regular + 0.25 * native,
                0.5 * regular + 0.5 * native,
                dispersive,
                dipole,
            ]
        ):
            new[:, :, 1:] = amp[..., None] * direction + err
            u[:, where], ok[:, where] = normalize(new, noise)
            out = scan(u, ok)
            hit = out[19] >= 2
            correct = (
                hit
                and abs((int(out[11]) - start + 512) % 1024 - 512) <= 1
                and abs(out[12] - period) <= 1
            )
            yield case, trial, int(out[7] > 0), int(out[8] > 0), int(hit), int(correct)


def main(sample):
    archive = load("TPA")
    native = pd.read_csv(HERE / (sample + ".csv"))
    selected = native[native.inject_p > 0]
    if sample == "aligned":
        from dispersion import align

        shifts = pd.read_csv(HERE / "shifts.csv").filter(regex="^shift_").to_numpy()
    source_rows = []
    catalogs = np.zeros((len(CASES), DRAWS, 4), dtype=int)
    for i, (index, row) in enumerate(selected.iterrows()):
        assert archive["star"][index] == row.star
        raw = archive["raw"][index]
        if sample == "aligned":
            raw = align(raw, shifts[index])
        total = np.zeros((len(CASES), 4), dtype=int)
        for case, trial, *values in source_trials(
            index,
            raw,
            archive["freq"][index],
            archive["good"][index],
            row.inject_start,
            row.inject_p,
        ):
            total[case] += values
            catalogs[case, trial] += values
        for label, counts in zip(CASES, total, strict=True):
            source_rows.append(
                [row.star, row.inject_start, row.inject_p, label, *counts]
            )
        if i % 20 == 0:
            print(i + 1, "of", len(selected), flush=True)
    stats = ["anchor", "pair", "hit", "correct"]
    bystar = pd.DataFrame(
        source_rows, columns=["star", "start", "period", "case", *stats]
    )
    bystar.to_csv(HERE / f"{sample}_stars.csv", index=False)
    trials = pd.DataFrame(
        [
            [name, j, *catalogs[k, j]]
            for k, name in enumerate(CASES)
            for j in range(DRAWS)
        ],
        columns=["case", "trial", *stats],
    )
    trials.to_csv(HERE / f"{sample}_catalogs.csv", index=False)
    print(sample, len(selected) * DRAWS, "trials per case")
    print(trials.groupby("case")[stats].sum())
    print("catalogs with one or more hits")
    print(trials.groupby("case").hit.apply(lambda v: (v > 0).sum()))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "TPA")
