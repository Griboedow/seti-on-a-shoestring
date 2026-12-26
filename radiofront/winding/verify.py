"""Recompute the complete anchor search without the C++ acceleration or its variance gate."""

import numpy as np
import pandas as pd

from dispersion import align
from inputs import HERE, centered, load, normalize
from recovery import experiment
from search import scan


def anchor_windows(u, ok):
    n = ok.shape[1]
    even = np.arange(0, len(u), 2)
    channels, starts = np.nonzero(ok[even])
    channels = even[channels]
    shifts = (starts[:, None] + np.arange(65)) % n
    length = np.cumprod(ok[channels[:, None], shifts], axis=1).sum(axis=1) - 1
    counts = [0, 0]
    fits = []
    for p in range(8, max(length, default=0) + 1):
        ids = np.flatnonzero(length >= p)
        counts[0] += len(ids)
        first, last = shifts[ids, 0], shifts[ids, p]
        chord = u[channels[ids], last] - u[channels[ids], first]
        ids = ids[np.linalg.norm(chord, axis=-1) <= 0.40]
        counts[1] += len(ids)
        if not len(ids):
            continue
        samples = u[channels[ids, None], shifts[ids, : p + 1]]
        order1 = np.fft.fft(samples[:, :p], axis=1)[:, 1, :] * 2 / p
        matrix = np.stack((order1.real, -order1.imag), axis=-1)
        left, singular, right = np.linalg.svd(matrix, full_matrices=False)
        basis = left @ right
        axis = np.cross(basis[:, :, 0], basis[:, :, 1])
        height = np.sum(axis * samples[:, :p].mean(axis=1), axis=1)
        radius = singular.mean(axis=1)
        norm = np.hypot(radius, height)
        radius = radius / norm
        height = height / norm
        swing = 2 * radius * np.linalg.norm(axis[:, :2], axis=1)
        valid = (radius >= 0.60) & (abs(axis[:, 2]) <= 0.90) & (swing >= 0.80)
        h = height[valid]
        r = radius[valid]
        alpha = np.linspace(0, 2 * np.pi, p + 1)
        plane = basis[valid] @ np.array([np.cos(alpha), np.sin(alpha)])
        models = (axis[valid] * h[:, None])[:, None, :] + r[
            :, None, None
        ] * plane.transpose(0, 2, 1)
        chords = np.linalg.norm(samples[valid] - models, axis=-1)
        rms = np.sqrt((chords**2).mean(axis=-1))
        for k in np.flatnonzero(rms <= 0.18):
            idx = ids[valid][k]
            fits.append((channels[idx], starts[idx], p, models[k], h[k], r[k]))
    return counts, fits


def transfer(u, ok, anchor):
    channel, start, p, model, h, r = anchor
    j = (start + np.arange(p + 1)) % ok.shape[1]
    rows = []
    for c in range(len(ok)):
        v = u[c, j]
        pol = v[:, 0] + 1j * v[:, 1]
        rotation = (
            np.angle(np.vdot(pol, model[:, 0] + 1j * model[:, 1]))
            if c != channel
            else 0
        )
        rot = pol * np.exp(1j * rotation)
        residual = np.column_stack([rot.real, rot.imag, v[:, 2]]) - model
        rms = np.sqrt(np.sum(residual**2) / (p + 1))
        close = np.linalg.norm(v[0] - v[-1])
        bins = np.count_nonzero(ok[c, j])
        passed = rms <= 0.18 and close <= 0.40 and bins == p + 1
        rows.append([channel, start, p, h, r, c, bins, close, rms, passed])
    return rows


def verify(name):
    archive = load(name)
    summary = pd.read_csv(HERE / ("aligned.csv" if name == "TPA" else name + ".csv"))
    if name == "TPA":
        shifts = pd.read_csv(HERE / "shifts.csv").filter(regex="^shift_").to_numpy()
    fits = []
    for index, row in summary.iterrows():
        data = archive["raw"][index]
        if name == "TPA":
            data = align(data, shifts[index])
        y, noise = centered(data, archive["good"][index])
        u, ok = normalize(y, noise)
        counts, anchors = anchor_windows(u, ok)
        assert counts == [row.searches, row.closed], index
        assert len(anchors) == row.anchors, index
        for anchor in anchors:
            results = transfer(u, ok, anchor)
            assert sum(x[-1] for x in results[::2]) == 1
            for line in results:
                fits.append([row.star, *line])
        if index % 250 == 0:
            print(name, index, flush=True)
    print(name, summary.searches.sum(), summary.closed.sum(), summary.anchors.sum())
    if fits:
        tab = pd.DataFrame(
            fits,
            columns=[
                "star",
                "anchor",
                "start",
                "period",
                "height",
                "radius",
                "channel",
                "usable_bins",
                "closure",
                "rms",
                "passed",
            ],
        )
        tab.to_csv(HERE / "anchors.csv", index=False, float_format="%.9g")
        print(
            tab[
                [
                    "star",
                    "anchor",
                    "start",
                    "period",
                    "channel",
                    "usable_bins",
                    "closure",
                    "rms",
                    "passed",
                ]
            ]
        )


def fixtures():
    rng = np.random.default_rng(42)
    for p in [8, 19, 32, 64]:
        t = np.linspace(0, 1, p + 1)
        idx = (1021 + np.arange(len(t))) % 1024
        signal = experiment(rng, t, np.linspace(945, 1625, 8))[0]
        u = np.zeros((8, 1024, 3))
        ok = np.zeros((8, 1024), dtype=bool)
        u[:, idx] = signal
        ok[:, idx] = True
        found = scan(u, ok)
        assert found[11] == 1021 and found[12] == p and found[19] == 4
        # Reverse the sense in the odd channels. No Q,U rotation can undo it.
        u[1::2, idx] = signal[1::2, ::-1]
        wrong = scan(u, ok)
        assert wrong[19] == 0
        ok[2::2] = False
        assert scan(u, ok)[8] == 0
    print("Wrapped template, reversed held-out turn and missing exposure checks passed")


if __name__ == "__main__":
    fixtures()
    verify("Lovell")
    verify("TPA")
