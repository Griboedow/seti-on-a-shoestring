"""Retrospective cross-correlation of background structure between ON visits."""

import numpy as np
import pandas as pd
from scipy.fft import irfft, rfft

from comb import ANCHORS, clean_mask
from matched import frequency, whiten
from original import original_on
from predict import NATIVE, REL_TIME, ROOT, STEP, F, V, hits
from retrieve import BLOCKS, raw

HALF = NATIVE // 2
LAG = np.arange(-820, 821)


def transforms(block, p, tab):
    x = whiten(p)
    keep = clean_mask(block, tab)
    use = x.reshape(16, 2, HALF).transpose(1, 0, 2)
    use[:, :, :1600] = 0
    use[:, :, -1600:] = 0
    use *= keep.reshape(2, 1, -1)
    # Isolate fine structure with a difference of two Gaussian filters.
    w = np.arange(HALF // 2 + 1) * 2 * np.pi / (STEP * HALF)
    response = np.exp(-0.5 * (w * 8) ** 2) - np.exp(-0.5 * (w * 200) ** 2)
    spec = rfft(use, axis=2) * response[None, None, :].astype("f4")
    norm2 = (abs(spec) ** 2).sum(axis=2, dtype="f8") * 2 / HALF
    return spec, np.sqrt(norm2)


def predictions(mid, j):
    dr = F[j] - F[0] + (V[j] - V[0]) * REL_TIME
    out = {
        "static": np.zeros(16),
        "same": dr,
        "opposite": -dr,
        "scaled": dr * mid / F[0],
    }
    for group, q in ANCHORS.groupby("family"):
        a, b = q.iloc[0], q.iloc[j]
        out[group] = (
            mid
            / a.mid_hz
            * (b.mid_hz - a.mid_hz + (b.rate_hz_s - a.rate_hz_s) * REL_TIME)
        )
    return out


def analyze(block, j, power, tab, r0):
    spec, norm = transforms(block, power, tab)
    first, initial = r0
    cc = irfft(first.conj() * spec, axis=2)
    results = []
    samples = []
    for h in (0, 1):
        # C(l) = sum I_first(x) I_other(x+l). A negative sign means downward motion.
        grid = cc[h][:, LAG] / (norm[h] * initial[h])[:, None]
        band = grid.mean(axis=0)
        ref = predictions(frequency(block, h * HALF + (HALF - 1) / 2), j)
        scores = {}
        for name, path in ref.items():
            scores[name] = np.mean(
                [np.interp(delta, LAG * STEP, row) for delta, row in zip(path, grid)]
            )
        idx = np.argmax(band)
        results.append(
            dict(
                block=block,
                visit=j + 1,
                half=h,
                lag_hz=LAG[idx] * STEP,
                peak=band[idx],
                **{f"lag_{name}": path.mean() for name, path in ref.items()},
                **{f"corr_{name}": v for name, v in scores.items()},
            )
        )
        if block in (235, 248):
            samples.extend(
                [
                    {
                        "block": block,
                        "visit": j + 1,
                        "half": h,
                        "lag_hz": k * STEP,
                        "correlation": y,
                    }
                    for k, y in zip(LAG, band)
                ]
            )
    return results, samples


def main():
    old = original_on()[1]
    atlas = hits()[::2]
    stats = []
    curves = []
    for block in [248] + BLOCKS:
        ref = transforms(block, old[0] if block == 248 else raw(block, 1)[1], atlas[0])
        for j in (1, 2):
            rows, ps = analyze(
                block,
                j,
                old[2 * j] if block == 248 else raw(block, j + 1)[1],
                atlas[j],
                ref,
            )
            stats.extend(rows)
            curves.extend(ps)
        print("Matched background structure", block, flush=True)
    table = pd.DataFrame(stats)
    table.to_csv(ROOT / "texture.csv", index=False, float_format="%.8f")
    pd.DataFrame(curves).to_csv(
        ROOT / "texture_profiles.csv", index=False, float_format="%.8f"
    )
    print(
        table[table.block.isin([235, 248])][
            [
                "block",
                "visit",
                "half",
                "lag_hz",
                "peak",
                "lag_A",
                "corr_A",
                "lag_same",
                "corr_same",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
