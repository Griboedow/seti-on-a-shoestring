"""Measure sensitivity of polarization rank to channel averaging, including a pure-ray example."""

import numpy as np
import pandas as pd

from coherence import HERE, METRICS, fit, gains, load, normalized, parameters, read


def synthetic(phase, freq, rm):
    angle = 2 * rm * (0.299792458 / freq) ** 2
    q = 0.8 * np.cos(angle) - 0.6 * np.sin(angle)
    u = 0.8 * np.sin(angle) + 0.6 * np.cos(angle)
    cos = np.cos(phase)
    return np.stack((0.8 * cos, q * cos, u * cos, 0.6 * np.sin(phase)), axis=-1)


def metrics(y, phase, index, start, width):
    results = []
    for block in np.unique(index // width):
        chan = (index // width) == block
        if chan.sum() < width // 2:
            continue
        pair = []
        for side in [0, 1]:
            ticks = np.arange(128)
            ticks = ticks[(ticks // 8) % 2 == side]
            cell = np.ix_(ticks + start, chan)
            h, cond, _ = fit(y[cell], phase[cell], index[chan], ticks)
            if cond > 4:
                break
            pair.append(h)
        if len(pair) == 2:
            results.append(gains(*pair))
    return len(results), normalized(np.sum(results, axis=0))


def main():
    rows = []
    for band in ["UHF", "S"]:
        index, observed, phase = parameters(band, read(band, "IQUV"), 0)
        freq = load(band)["freq"] / 1000
        for model, y in [
            ("data", observed),
            ("fixed", synthetic(phase, freq, 0)),
            ("rotated", synthetic(phase, freq, 214)),
        ]:
            for width in (32, 16, 8, 4):
                for gate, start in [("early", 0), ("late", 384)]:
                    n, scores = metrics(y, phase, index, start, width)
                    if model == "fixed":
                        np.testing.assert_allclose(
                            scores, [1.0, 1.0, 0.32, 0.0], atol=1.0e-10
                        )
                    rows.append([band, model, width, gate, n, *scores])
    table = pd.DataFrame(
        rows, columns=["band", "model", "width", "quarter", "n", *METRICS]
    )
    table.to_csv(HERE / "bandwidth.csv", index=False, float_format="%.10g")
    print(
        table[table.model != "fixed"]
        .groupby(["band", "model", "width"])[["n", "full", "trace", "gain_second"]]
        .mean()
    )


if __name__ == "__main__":
    main()
