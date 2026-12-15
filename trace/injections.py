"""Conditional sensitivity to scaled Gaussian copies in the measured backgrounds."""

import numpy as np
import pandas as pd
from scipy.fft import rfft
from scipy.signal import find_peaks

from matched import FAMILIES, STRIDE, convolve, family_path, fixed_path, whiten
from predict import NATIVE, ROOT, STEP
from retrieve import BLOCKS, FORECAST, LOCATIONS, raw, verify_freeze
from search import load

SEG = 4096
FRACTIONS = (0.0, 0.25, 0.5, 1.0)
N_TEST = 16
HALF = 144
RNG_SEED = 7051501


def heights():
    med = (
        pd.read_csv(ROOT / "local_rows.csv")
        .query("model=='on'")
        .groupby("scan")
        .fractional_power.median()
    )
    return med.to_numpy()


def profiles(powers, amounts, paths, starts, origin, scales, observed):
    """Retest a complete 4096-bin whitening segment under each fraction.

    Keep the global block scale, the translated controls and the model fixed.
    The local Gaussian and references stay well inside the segment for each visit.
    """
    shifts = np.arange(-HALF, HALF + 1, STRIDE) if len(observed) == 0 else np.array([0])
    cube = np.empty((3, len(FRACTIONS), len(shifts)))
    counts = np.empty_like(cube, dtype="i2")
    for i, ((offset, width), raw_visit) in enumerate(zip(paths, powers)):
        first = starts[i]
        xx = raw_visit[:, first : first + SEG].astype("f8")
        rel = origin[i] - first
        assert np.min(rel + offset) - 10 * width >= HALF
        assert np.max(rel + offset) + 10 * width < SEG - HALF
        spectrum = np.arange(SEG) - rel
        inject = np.exp(-0.5 * ((spectrum[None, :] - offset[:, None]) / width) ** 2)
        inject *= amounts[i] * np.median(xx, axis=1, keepdims=True)
        for j, frac in enumerate(FRACTIONS):
            arr = convolve(rfft(whiten(xx + frac * inject)), offset, width)
            window = arr[:, rel + shifts]
            center, scale = scales[i]
            cube[i, j] = (window.sum(axis=0, dtype="f8") - center) / scale
            counts[i, j] = (window > 0).sum(axis=0)
        if len(observed):
            assert abs(observed[i] - cube[i, 0, 0]) < 0.01
    return shifts, cube, counts


def fixed(block, powers, rng, amps):
    rows = []
    for name, q in FORECAST[
        (FORECAST.block == block) & (FORECAST.kind != "known")
    ].groupby("name"):
        v = [load(name, j) for j in (1, 2, 3)]
        floor = np.min([t["z"] for t in v], axis=0)
        null = np.sort(floor[np.isfinite(floor)])
        scales = [(t["center"], t["scale"]) for t in v]
        tracks = [fixed_path(r) for r in q.sort_values("visit").itertuples()]
        k0 = np.array([p[0] for p in tracks])
        paths = [(o, w) for k, o, w in tracks]
        centers = np.arange(SEG // 2, NATIVE, SEG)
        delta = centers - k0[0]
        delta = delta[(abs(delta * STEP) <= 500000) & (abs(delta * STEP) > 4000)]
        for trial, move in enumerate(rng.choice(delta, N_TEST, replace=False)):
            origin = k0 + move
            starts = origin // SEG * SEG
            observed = np.array([x["z"][len(floor) // 2 + move] for x in v])
            _, z, counts = profiles(
                powers, amps, paths, starts, origin, scales, observed
            )
            for i, frac in enumerate(FRACTIONS):
                mn = min(z[:, i, 0])
                rank = len(null) - np.searchsorted(null, mn, side="left") + 1
                adj = min(1.0, 41 * rank / (len(null) + 1))
                passed = adj <= 0.025 and mn >= 3 and min(counts[:, i, 0]) >= 10
                rows.append(
                    {
                        "group": "fixed",
                        "block": block,
                        "model": name,
                        "trial": trial,
                        "fraction": frac,
                        "training": np.nan,
                        "recovered": bool(passed),
                        "floor": mn,
                    }
                )
    return rows


def free(block, powers, rng, amps, train, null, multiplier=1):
    rows = []
    for family in FAMILIES:
        key = f"{block}_{family}"
        v = [load(key, j) for j in (1, 2, 3)]
        scales = [(t["center"], t["scale"]) for t in v]
        paths = [family_path(block, family, j) for j in (1, 2, 3)]
        selected = train[(train.block == block) & (train.model == family)]
        cutoff = selected[["z1", "z2"]].min(axis=1).min()
        for trial, segment in enumerate(
            rng.choice(np.arange(1, NATIVE // SEG - 1), N_TEST, replace=False)
        ):
            starts = np.full(3, segment * SEG)
            origin = starts + SEG // 2
            shifts, z, counts = profiles(
                powers, amps, paths, starts, origin, scales, []
            )
            old = np.stack([x["z"][origin[0] + shifts] for x in v])
            assert np.max(abs(old - z[:, 0])) < 0.01
            for i, frac in enumerate(FRACTIONS):
                weaker = np.minimum(z[0, i], z[1, i])
                peaks = find_peaks(weaker, distance=np.ceil(250 / (STRIDE * STEP)))[0]
                peaks = peaks[
                    (abs(shifts[peaks]) <= paths[0][1]) & (weaker[peaks] >= cutoff)
                ]
                tr = len(peaks) > 0
                ix = peaks[np.argmax(weaker[peaks])] if tr else np.argmin(abs(shifts))
                mn = min(z[:, i, ix])
                adj = (1 + len(null) - np.searchsorted(null, mn, side="left")) / (
                    len(null) + 1
                )
                recovered = (
                    tr
                    and multiplier * adj <= 0.025
                    and mn >= 3
                    and min(counts[:, i, ix]) >= 10
                )
                rows.append(
                    {
                        "group": "free",
                        "block": block,
                        "model": family,
                        "trial": trial,
                        "fraction": frac,
                        "training": tr,
                        "recovered": bool(recovered),
                        "floor": mn,
                    }
                )
    return rows


def main():
    verify_freeze()
    rng = np.random.default_rng(RNG_SEED)
    null = np.sort(pd.read_csv(ROOT / "null_maxima.csv").maximum.to_numpy())
    training = pd.read_csv(LOCATIONS)
    rows = []
    amps = heights()
    for block in BLOCKS:
        powers = [raw(block, j)[1] for j in (1, 2, 3)]
        rows.extend(fixed(block, powers, rng, amps))
        rows.extend(free(block, powers, rng, amps, training, null))
        print("Injected", block, flush=True)
    data = pd.DataFrame(rows)
    for keys, path in [
        (["group", "block", "model", "fraction"], "injections.csv"),
        (["group", "fraction"], "sensitivity.csv"),
    ]:
        table = data.groupby(keys, as_index=False).agg(
            n=("trial", "size"),
            passed_training=("training", "sum"),
            n_recovered=("recovered", "sum"),
            recovery=("recovered", "mean"),
            median_floor=("floor", "median"),
        )
        table["passed_training"] = table.passed_training.astype(float)
        table.loc[table.group == "fixed", "passed_training"] = np.nan
        table.to_csv(ROOT / path, index=False, float_format="%.7f")
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
