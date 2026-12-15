"""Repeat the full clock selection with randomized phases and two stress models."""

import numpy as np
import pandas as pd

from search import ROOT, SEED, TOP, population

DRAWS = 1999
BLOCK = 128
MODELS = ("spectrum", "resonance", "instrument")
LC_MIN = 29.4244


def standardized(w):
    # A local O-C line is arbitrary. Remove it independently in each half.
    fit = np.polyfit(w.n, w.y, 1, w=1 / w.e)
    return (w.y - np.polyval(fit, w.n)) / w.e


def random_phases(w, rng, count):
    z = standardized(w)
    grid = np.arange(w.n[0], w.n[-1] + 1)
    full = np.interp(grid, w.n, z)
    magnitudes = np.abs(np.fft.rfft(full))
    phases = rng.uniform(-np.pi, np.pi, size=(count, len(magnitudes)))
    phases[:, 0] = 0
    if len(full) % 2 == 0:
        phases[:, -1] = rng.integers(0, 2, size=count) * np.pi
    sim = np.fft.irfft(magnitudes * np.exp(1j * phases), n=len(grid))[:, w.n - grid[0]]
    # Put the exact observed standardized values back in the simulated order.
    order = np.argsort(sim, axis=1)
    np.put_along_axis(sim, order, np.broadcast_to(np.sort(z), order.shape), axis=1)
    return sim.T * w.e[:, None]


def synth(w, rng, count, model, shared=None):
    if model == "spectrum":
        return random_phases(w, rng, count)
    y = rng.normal(size=(len(w.n), count)) * w.e[:, None]
    n = w.n[:, None]
    t = w.t[:, None]
    a, b, c, d, e = shared
    if model == "resonance":
        # Long sinusoid plus a short synodic term of a near-j:(j-1) pair.
        cycles = 25 * 5**a
        j = np.where(b < 0.5, 2.0, 3.0)
        ratio = j / (j - 1 + np.where(c < 0.5, -1.0, 1.0) / cycles)
        clock = 5 * np.sin(2 * np.pi * (n / cycles + d)) + 0.7 * np.sin(
            2 * np.pi * (n * (1 - 1 / ratio) + e)
        )
    else:
        phase = t * 1440 / LC_MIN
        clock = 1.5 * np.sin(2 * np.pi * (phase + a)) + 0.6 * np.sin(
            2 * np.pi * (2 * phase + b)
        )
        season = np.floor(4 * (t / 372.5 + c))
        clock += np.cos(np.pi * 0.5 * season + 2 * np.pi * d)
    return y + np.median(w.e) * clock


def peaks(scores):
    return np.maximum(0, scores.max(axis=0)), np.maximum(0, -scores.min(axis=0))


def selection(stats):
    pos, neg, latepos, lateneg = stats
    early = np.maximum(pos, neg)
    late = np.where(pos >= neg, latepos, lateneg)
    combined = np.minimum(early, late)
    top = np.argsort(-early, axis=0, kind="stable")[:TOP]
    rep = np.take_along_axis(combined, top, axis=0).max(axis=0)
    return np.stack((early.max(axis=0), rep, combined.max(axis=0)))


def observed(raw, keys):
    return np.array(
        [[*peaks(raw[k][0].score()), *peaks(raw[k][1].score())] for k in keys]
    ).transpose(1, 0, 2)


def lag_corr(w, z, lag):
    i, j = np.where(np.subtract.outer(w.n, w.n) == lag)
    if len(i) < 8:
        return np.nan
    a = z[i] - z[i].mean(axis=0)
    b = z[j] - z[j].mean(axis=0)
    return np.median(
        (a * b).sum(axis=0) / np.sqrt((a * a).sum(axis=0) * (b * b).sum(axis=0))
    )


def simulate(raw, meta, keys, model, seed):
    rng = np.random.default_rng(seed)
    peaks_all = np.empty((4, len(keys), DRAWS))
    diagnostics = []
    for i, k in enumerate(keys):
        for start in range(0, DRAWS, BLOCK):
            count = min(BLOCK, DRAWS - start)
            shared = rng.random((5, count))
            for half, w in enumerate(raw[k]):
                y = synth(w, rng, count, model, shared)
                if start == 0 and model == "spectrum":
                    for lag in (1, 3, 10):
                        diagnostics.append(
                            {
                                "KOI": k,
                                "half": half,
                                "long_ttv": meta.at[k, "long_ttv"],
                                "lag": lag,
                                "data": lag_corr(w, standardized(w)[:, None], lag),
                                "surrogate_median": lag_corr(w, y / w.e[:, None], lag),
                            }
                        )
                peaks_all[half * 2 : half * 2 + 2, i, start : start + count] = peaks(
                    w.score(y)
                )
    return peaks_all, diagnostics


def shuffled(raw, keys, obs):
    """Preserve each real time series, breaking only the early-late host link."""
    rng = np.random.default_rng(SEED + 107)
    order = np.argsort([raw[k][1].count for k in keys], kind="stable")
    result = np.repeat(obs, DRAWS, axis=2)
    for group in np.array_split(order, max(1, len(order) // 12)):
        mix = group[np.argsort(rng.random((len(group), DRAWS)), axis=0)]
        result[2:, group, :] = obs[2:, mix, 0]
    return result


def main():
    raw, meta = population()
    records = []
    nulls = []
    diagnostics = []
    for group in ("CONFIRMED", "CANDIDATE"):
        keys = [
            k
            for k in raw
            if meta.at[k, "SNR"] >= 10 and meta.at[k, "koi_disposition"] == group
        ]
        obs = observed(raw, keys)
        point = selection(obs)[:, 0]
        for j, model in enumerate((*MODELS, "shuffle_hosts")):
            if model == "shuffle_hosts":
                stats = shuffled(raw, keys, obs)
            else:
                stats, checks = simulate(
                    raw, meta, keys, model, SEED + j + 1000 * (group == "CANDIDATE")
                )
                diagnostics.extend(checks)
            null = selection(stats)
            for i, label in enumerate(("early", "top10_repeated", "all_repeated")):
                if i == 0 and model == "shuffle_hosts":
                    continue
                dist = null[i]
                hits = int((dist >= point[i]).sum())
                records.append(
                    {
                        "cohort": group,
                        "model": model,
                        "test": label,
                        "observed": point[i],
                        "exceedances": hits,
                        "trials": DRAWS,
                        "p_plus_one": (1 + hits) / (1 + DRAWS),
                        "median": np.median(dist),
                        "q95": np.quantile(dist, 0.95),
                    }
                )
            nulls.append(
                pd.DataFrame(
                    {
                        "cohort": group,
                        "model": model,
                        "draw": np.arange(DRAWS),
                        "early": null[0],
                        "top10_repeated": null[1],
                        "all_repeated": null[2],
                    }
                )
            )
            print(
                group,
                model,
                point.round(3),
                (null >= point[:, None]).sum(axis=1),
                flush=True,
            )
    pd.DataFrame(records).to_csv(
        ROOT / "controls.csv", index=False, float_format="%.9g"
    )
    pd.DataFrame(diagnostics).to_csv(
        ROOT / "lag_check.csv", index=False, float_format="%.9g"
    )
    pd.concat(nulls).to_csv(
        ROOT / "trials.csv.gz",
        index=False,
        float_format="%.9g",
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    main()
