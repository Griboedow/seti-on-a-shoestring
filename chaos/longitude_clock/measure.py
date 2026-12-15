"""Reproduce the two Parkes peak coordinates and translate measured profiles."""
import csv
import numpy as np
from lock import HERE, PARK

STAGES = "ABC"
N = 1300
SHIFTS = (-16, -4, 0, 4, 16)


def positions(row_correction=True):
    # Results are [stretch, frequency set, rotation]. Each shift translates
    # the whole gate inside measured support before refitting the peak.
    w = np.loadtxt(PARK / "template.csv", delimiter=",", skiprows=1, usecols=2)[144:241]
    with np.load(PARK / "gates.npz") as f:
        base = f["mean"] if row_correction else np.zeros_like(f["mean"])
        i = f["centers"][:3900, None] + np.arange(-192, 193)
        off = (f["offsum"][:3900] - base[(i - 768) // 2048].sum(axis=1)
               - base[(i + 768) // 2048].sum(axis=1))
        peaks = {}
        for label, delay in [("on", 0), ("control", 500)]:
            gate = f[label][:3900] - base[(i + delay) // 2048] - (off / 770)[:, None, :]
            windows = np.lib.stride_tricks.sliding_window_view(gate, 97, axis=1)
            response = np.einsum("ntck,k->ntc", windows[:, 48:241], w, optimize=False)
            for d in (SHIFTS if label == "on" and row_correction else (0,)):
                # In the 193 measured positions [-96,96], search [-80-d,80-d].
                z = response[:, 16-d:177-d].argmax(axis=1) - 80
                key = d if label == "on" else "control"
                peaks[key] = z.reshape(3, N, 2).transpose(0, 2, 1)
                for k in (0, 127, 1299, 2599, 3899):
                    for band in range(2):
                        check = np.correlate(gate[k, :, band], w, "valid")[64-d:225-d]
                        if z[k, band] != check.argmax() - 80:
                            raise ValueError("Inconsistent shift or gate boundaries")
    if row_correction:
        # The published earlier measurements use medians only.
        with (HERE.parent / "repeat_sky" / "J0953_sky.csv").open() as f:
            for x, row in zip(peaks[0], csv.DictReader(f), strict=True):
                count = (x > np.median(x, axis=1, keepdims=True)).sum(axis=1)
                if count.tolist() != [int(row["first"]), int(row["second"])]:
                    raise ValueError("Mismatch with the earlier observations")
    return peaks


def cycle(rng, p):
    word = rng.choice([-1, 1], size=p)
    return word[(np.arange(N) + rng.integers(p, size=(3, 1))) % p]


def trials(peaks, trial):
    # The first three trials reproduce the previous PCG64 draws exactly.
    rng = np.random.default_rng([31561, 0, trial])
    word = cycle(rng, 50)
    iid = rng.choice([-1, 1], size=(3, N))
    x = peaks[0]
    for amp, signs, period in [(4, word, 50), (16, word, 50), (16, iid, 0)]:
        yield "fitted", amp, period, x + amp * signs[:, None]
        yield "refit", amp, period, np.where(signs[:, None] > 0, peaks[amp], peaks[-amp])
    for p in (25, 37, 50, 73, 100, 127):
        fresh = cycle(np.random.default_rng([47731, p, trial]), p)
        yield "fresh", 16, p, x + 16 * fresh[:, None]
    for j, lens in enumerate([(47, 50, 53), (50, 50, 50)]):
        rng = np.random.default_rng([48235, j, trial])
        independent = np.stack([rng.choice([-1, 1], size=p)[(np.arange(N) + rng.integers(p)) % p]
                                for p in lens])
        yield ("different_words" if j else "changing"), 16, (50 if j else 0), x + 16 * independent[:, None]
