"""Predict measured polarization from scalar intensity with a channel-specific gain."""

import numpy as np
import pandas as pd

from coherence import HERE, load, parameters, read


def projections(y, phase, start):
    halves = []
    for side in [0, 1]:
        t = np.arange(128)
        subset = start + t[(t // 8) % 2 == side]
        samples = y[subset] - y[subset].mean(axis=0)
        waves = np.stack([np.cos(phase[subset]), np.sin(phase[subset])], axis=-1)
        halves.append(np.einsum("tcs,tcj->cjs", samples, waves) / len(subset))
    return np.array(halves)


def predict(coeff):
    i = coeff[:, :, :, 0]
    p = coeff[:, :, :, 1:]
    gain = np.sum(i[:, :, :, None] * p, axis=2) / np.sum(i * i, axis=2)[..., None]
    norm = np.linalg.norm(gain, axis=-1)
    target = p[::-1]
    power = np.sum(p * p)

    def saved(estimate):
        return 1 - np.sum((target - estimate) ** 2) / power

    stats = [np.sqrt(power / np.sum(i * i)), np.median(norm), saved(p)]
    trial = i[::-1, :, :, None] * gain[:, :, None, :]
    for cap in (0.01, 0.10, 1.0, np.inf):
        factor = np.minimum(1.0, cap / np.maximum(norm, 1.0e-30))
        stats.append(saved(trial * factor[:, :, None, None]))
    return np.array(stats)


def main():
    rows = []
    for band in ["UHF", "S"]:
        _, values, phase = parameters(band, read(band, "IQUV"), 0)
        theta = -2 * 214 * (299.792458 / load(band)["freq"]) ** 2
        intensity = values[:, :, 0]
        zeros = np.zeros_like(intensity)
        for tag, data in [
            ("observed", values),
            (
                "linear",
                np.stack(
                    [
                        intensity,
                        0.1 * intensity * np.cos(theta),
                        0.1 * intensity * np.sin(theta),
                        zeros,
                    ],
                    axis=-1,
                ),
            ),
            ("circular", np.stack([intensity, zeros, zeros, 0.1 * intensity], axis=-1)),
            (
                "quadrature",
                np.stack([np.cos(phase), zeros, zeros, np.sin(phase)], axis=-1),
            ),
        ]:
            for quarter, start in [("early", 0), ("late", 384)]:
                stats = predict(projections(data, phase, start))
                if tag in ("linear", "circular"):
                    np.testing.assert_allclose(stats[0:2], 0.1, atol=1.0e-10)
                    np.testing.assert_allclose(stats[4:], 1.0, atol=1.0e-10)
                rows.append([band, quarter, tag, *stats])
    table = pd.DataFrame(
        rows,
        columns=[
            "band",
            "quarter",
            "model",
            "norm_ratio",
            "median_gain",
            "direct",
            "cap01",
            "cap10",
            "cap100",
            "free",
        ],
    )
    print(table.to_string(index=False))
    table.to_csv(HERE / "leakage.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
