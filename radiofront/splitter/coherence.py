"""Cross-predict the complex polarization harmonic in separate subsets of PTUSE data."""

import json

import numpy as np
import pandas as pd

from inputs import HERE, load
from motion import DURATION, read

DRAWS = 1023
METRICS = ("full", "rank_one", "trace", "gain_second")


def matrix(stokes):
    i, q, u, v = np.moveaxis(stokes, -1, 0)
    return (
        np.stack((i + q, u + 1j * v, u - 1j * v, i - q), axis=-1).reshape(
            *i.shape, 2, 2
        )
        / 2
    )


def rank_one(h):
    left, singular, right = np.linalg.svd(h, full_matrices=False)
    return left[..., :, :1] * singular[..., 0, None, None] @ right[..., :1, :]


def trace_component(h):
    return np.trace(h, axis1=-2, axis2=-1)[..., None, None] * np.eye(2) / 2


def modes(h):
    return h, rank_one(h), trace_component(h)


def product(a, b):
    return np.sum((a.conj() * b).real, axis=(-1, -2))


def gains(a, b):
    norm = 0.5 * (product(a, a) + product(b, b))
    values = []
    for x, y in zip(modes(a), modes(b), strict=True):
        values.append(
            product(x, b) + product(y, a) - 0.5 * (product(x, x) + product(y, y))
        )
    return np.stack([norm, *values, values[0] - values[1]], axis=-1)


def double_center(x):
    first = x - x.mean(axis=0, keepdims=True)
    return first - first.mean(axis=1, keepdims=True)


def fit(y, phase, index, tick):
    design = np.stack([np.cos(phase), np.sin(phase)], axis=-1)
    x = double_center(design).reshape(-1, 2)
    data = double_center(y).reshape(-1, 4)
    coeff, _, _, singular = np.linalg.lstsq(x, data, rcond=None)
    cond = singular[0] / singular[1]
    result = matrix(coeff[0] - 1j * coeff[1])
    residual = data - x @ coeff
    left = np.linalg.solve(x.T @ x, x.T)
    weights = left[0] - 1j * left[1]
    # Share a sign across time-frequency rectangles, including the two channel subsets.
    cells = (8 * (tick[:, None] // 16) + (index[None, :] % 32) // 4).ravel()
    bycell = np.zeros((64, 4), dtype=complex)
    np.add.at(bycell, cells, weights[:, None] * residual)
    return result, cond, bycell


def parameters(band, y, rotation):
    d = load(band)
    freq = d["freq"] / 1000
    values = y.transpose(1, 0, 2).copy() / d["sigma_i"][None, :, None]
    if rotation:
        angle = 2 * rotation * (0.299792458 / freq) ** 2
        linear = (values[:, :, 1] + 1j * values[:, :, 2]) * np.exp(1j * angle)
        values[:, :, 1] = linear.real
        values[:, :, 2] = linear.imag
    t = ((np.arange(512) + 0.5) / 512 - 0.5) * DURATION[band] / 1000
    a, b, c = np.array(json.loads((HERE / "trajectory.json").read_text()))
    phase = 2 * np.pi * (a + b * t + c * t * t)[:, None] * freq
    return d["index"], values, phase


def estimates(index, y, phase, start, by_time):
    for block in range(32):
        pairs = []
        for side in [0, 1]:
            ticks = np.arange(128)
            channels = index // 32 == block
            if by_time:
                ticks = ticks[(ticks // 8) % 2 == side]
            else:
                channels &= index % 2 == side
            if channels.sum() < (16 if by_time else 8):
                break
            cell = np.ix_(ticks + start, channels)
            result = fit(y[cell], phase[cell], index[channels], ticks)
            if result[1] > 4:
                break
            pairs.append(result)
        if len(pairs) == 2:
            yield block, pairs


def reference(a, b, noise_a, noise_b, rng):
    avg = 0.5 * (a + b)
    signs = rng.choice([-1.0, 1.0], size=(DRAWS, 64))
    first = matrix(signs @ noise_a)
    second = matrix(signs @ noise_b)
    for base in [avg - trace_component(avg), rank_one(avg), avg]:
        yield gains(first + base, second + base)


def normalized(stats):
    return stats[..., 1:] / stats[..., :1]


def main():
    rng = np.random.default_rng(40824)
    rows = []
    grouped = []
    controls = []
    for band in ["UHF", "S"]:
        values = read(band, "IQUV")
        for label, rotation, by_time in [
            ("main", 0, False),
            ("plus", 214, False),
            ("minus", -214, False),
            ("time", 0, True),
        ]:
            index, y, phase = parameters(band, values, rotation)
            for segment, start in [("early", 0), ("late", 384)]:
                entries = []
                null = np.zeros((3, DRAWS, 5))
                for block, (one, two) in estimates(index, y, phase, start, by_time):
                    a, conda, noise_a = one
                    b, condb, noise_b = two
                    scores = gains(a, b)
                    entries.append(scores)
                    if label == "main":
                        for j, case in enumerate(
                            reference(a, b, noise_a, noise_b, rng)
                        ):
                            null[j] += case
                    rows.append([label, band, segment, block, conda, condb, *scores])
                stats = normalized(np.sum(entries, axis=0))
                grouped.append([label, band, segment, len(entries), *stats])
                if label == "main":
                    controls.append(normalized(null))
    table = pd.DataFrame(
        rows,
        columns=[
            "test",
            "band",
            "quarter",
            "block",
            "cond_a",
            "cond_b",
            "norm",
            *METRICS,
        ],
    )
    table.to_csv(HERE / "rank_blocks.csv", index=False, float_format="%.10g")
    result = pd.DataFrame(grouped, columns=["test", "band", "quarter", "n", *METRICS])
    result.to_csv(HERE / "rank_groups.csv", index=False, float_format="%.10g")
    print(result.to_string(index=False))
    observed = result[result.test == "main"][list(METRICS)].mean().to_numpy()
    print("Observed", observed)
    refs = np.mean(controls, axis=0)
    summary = []
    for j, key in enumerate(["traceless", "single", "full"]):
        for k, metric in enumerate(METRICS):
            draws = refs[j, :, k]
            rank = (1 + np.count_nonzero(draws >= observed[k])) / (len(draws) + 1)
            summary.append(
                [key, metric, observed[k], *np.percentile(draws, [0.5, 50, 99.5]), rank]
            )
    cal = pd.DataFrame(
        summary,
        columns=["model", "metric", "observed", "q005", "median", "q995", "upper_rank"],
    )
    cal.to_csv(HERE / "rank_controls.csv", index=False, float_format="%.10g")
    print(cal.to_string(index=False))


if __name__ == "__main__":
    main()
