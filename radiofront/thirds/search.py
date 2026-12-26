"""Test third-harmonic radio recurrence against matched optical clocks."""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPEATS = 64
JITTER = 128
SCENARIOS = [(3, 0.2, False), (3, 1, False), (3, 1, True), (1, 1, False), (2, 1, False)]
SHUFFLES = 19999


def unit(x):
    """Center and normalize the last axis. Constant vectors carry no score."""
    y = x - x.mean(axis=-1, keepdims=True)
    norm = np.linalg.norm(y, axis=-1, keepdims=True)
    return y / np.where(np.ptp(x, axis=-1, keepdims=True) > 0, norm, np.inf)


def selected(data):
    sample = []
    for name, q in data.groupby("star"):
        t = q.midpoint_s.to_numpy() / 86400
        if len(t) >= 8 and np.ptp(t) >= 2:
            sample.append((q.period_d.iloc[0], name, q.error_d.iloc[0], q))
    ordered = sorted(sample)
    for start in range(0, len(ordered) - 15, 16):
        for j in range(start, start + 8):
            pair = ordered[j], ordered[j + 8]
            if pair[1][0] > 1.5 * pair[0][0]:
                continue
            entries = []
            for p, name, dp, q in pair:
                t = q.midpoint_s.to_numpy() / 86400
                a, b = np.triu_indices(len(t), k=1)
                dt = abs(t[a] - t[b])
                mask = np.logical_and.reduce(
                    [(dt >= 0.2 * r) & (dt * s <= 0.05 * r * r) for r, _, s, _ in pair]
                )
                entries.append((name, q, t, a[mask], b[mask], dt[mask]))
            if min(len(row[-1]) for row in entries) >= 8:
                yield entries


def correlations(y, periods, a, b, dt):
    """One row per perturbation or clock, three columns for harmonics."""
    xc = y - y.mean(axis=-1, keepdims=True)
    products = unit(xc[..., a] * xc[..., b])
    phase = 2 * np.pi * dt / np.asarray(periods)[..., None]
    return np.stack(
        [(products * unit(np.cos(h * phase))).sum(axis=-1) for h in (1, 2, 3)], axis=-1
    )


def evaluate(star, swapped, seeds):
    name, q, t, a, b, dt = star
    p, err = q.period_d.iloc[0], q.error_d.iloc[0]
    jitter, inj = seeds
    flux = q.I.to_numpy()
    trials = [flux[None, :], q.V.to_numpy()[None, :]]
    for harmonic, rate, uncertain in SCENARIOS:
        active = inj.random((REPEATS, 1)) < rate
        period = inj.normal(p, err, (REPEATS, 1)) if uncertain else p
        phase = ((t - t.min()) * harmonic / period + inj.random((REPEATS, 1))) % 1
        trials.append(np.maximum(flux, active & (np.minimum(phase, 1 - phase) <= 0.1)))
    y = np.concatenate(trials)
    native = correlations(y, p, a, b, dt)
    other = correlations(y, swapped, a, b, dt)
    perturbed = correlations(flux, jitter.normal(p, err, JITTER), a, b, dt)
    row = {
        "star": name,
        "period": p,
        "other_period": swapped,
        "ambiguous": q.ambiguous.iloc[0],
        "visits": len(t),
        "pairs": len(dt),
        "I": flux.sum(),
        "V": abs(q.V).sum(),
        "both_I": (flux[a] * flux[b]).sum(),
        "both_V": abs(q.V.to_numpy()[a] * q.V.to_numpy()[b]).sum(),
    }
    for mode, c in (("own", native), ("other", other)):
        for j, label in enumerate(("I", "V")):
            row.update({f"{label}_{mode}_{m + 1}": c[j, m] for m in range(3)})
    return row, native, other, perturbed


def score(x):
    return x[..., 2] - (x[..., 0] + x[..., 1]) / 2


def test(own, partner, signs):
    # Both stars in a matched pair swap at once. Calls use a fixed list of time pairs.
    d = (score(own) - score(partner)).reshape(len(signs.T), 2, -1).sum(axis=1)
    observed = d.sum(axis=0)
    rank = (1 + np.sum(signs @ d >= observed - 1e-12, axis=0)) / (SHUFFLES + 1)
    h = own.mean(axis=0)
    contrast = observed / len(own)
    passed = (contrast > 0) & (h[:, 2] > h[:, :2].max(axis=1)) & (rank <= 0.01)
    return contrast, h, rank, passed


def run():
    data = pd.read_csv(
        HERE / "visits.csv.gz",
        converters={"period_d": float, "error_d": float, "midpoint_s": float},
    )
    rng, jitter, inj = [np.random.default_rng(i) for i in [3871, 3872, 3873]]
    sources, summary, recovery = [], [], []
    success = []
    for half, group in data.groupby("half"):
        outputs = []
        for pair_id, stars in enumerate(selected(group)):
            for star, neighbor in zip(stars, stars[::-1]):
                r, *c = evaluate(star, neighbor[1].period_d.iloc[0], (jitter, inj))
                r.update(half=half, pair_id=pair_id)
                outputs.append((r, *c))
        rows, own, partner, perturbed = zip(*outputs)
        sources.extend(rows)
        own, partner, perturbed = map(np.stack, (own, partner, perturbed))
        signs = rng.choice([-1.0, 1.0], size=(SHUFFLES, len(rows) // 2))
        good = np.array([r["ambiguous"] == 0 for r in rows]).reshape(-1, 2).all(axis=1)
        for label, mask in [("all", np.ones(len(good), bool)), ("clean", good)]:
            if not mask.any():
                continue
            keep = mask.repeat(2)
            stop = 2 if label == "clean" else None
            delta, h, p, ok = test(
                own[keep, :stop], partner[keep, :stop], signs[:, mask]
            )
            # Perturb only the target's clock, retaining its paired reference.
            ds = score(perturbed[keep]).mean(axis=0) - score(partner[keep, 0]).mean()
            for i, channel in enumerate(["I", "V"]):
                r = {
                    "half": half,
                    "sample": label,
                    "channel": channel,
                    "stars": keep.sum(),
                    "h1": h[i, 0],
                    "h2": h[i, 1],
                    "h3": h[i, 2],
                    "contrast": delta[i],
                    "p": p[i],
                    "pass": int(ok[i]),
                }
                if channel == "I":
                    r.update(
                        zip(
                            ("jitter05", "jitter50", "jitter95"),
                            np.quantile(ds, [0.05, 0.5, 0.95]),
                        )
                    )
                summary.append(r)
            if label == "all":
                success.append(ok[2:].reshape(-1, REPEATS))
    for (m, f, perturb), left, right in zip(SCENARIOS, *success):
        recovery.append(
            {
                "sweeps": m,
                "fraction": f,
                "period_error": int(perturb),
                "trials": REPEATS,
                "first": left.sum(),
                "second": right.sum(),
                "both": (left & right).sum(),
            }
        )
    for name, rows in [
        ("scores", sources),
        ("results", summary),
        ("recovery", recovery),
    ]:
        df = pd.DataFrame(rows)
        df.to_csv(HERE / (name + ".csv"), index=False, float_format="%.10g")
        if name == "scores":
            print(
                df.groupby("half")[
                    ["visits", "pairs", "I", "V", "both_I", "both_V"]
                ].sum()
            )
        else:
            print(df.to_string(index=False))


if __name__ == "__main__":
    run()
