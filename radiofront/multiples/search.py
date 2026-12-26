"""Test exact harmonic transfer from one base component to two higher lines."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import binom

from reduce import BANDS, HERE

C = 299792.458
REST = np.array([43.122080, 86.243442, 129.363359])
WIDTH = 0.4
TRIALS = 1024


def predict(v, model="harmonic"):
    frequency = REST.round(3) if model == "rounded" else REST
    shifts = C * (1 - np.array([2, 3]) * frequency[0] / frequency[1:])
    if model == "gas":
        shifts = np.zeros(2)
    if model == "mirror":
        shifts = -shifts
    return v[..., None] + (1 - v[..., None] / C) * shifts


def matched(v, upper, model="harmonic"):
    expected = predict(v, model)
    levels = []
    for j in (0, 1):
        gap = np.abs(upper[j][..., None, :] - expected[None, :, :, j, None])
        levels.append(np.any(gap <= WIDTH + 1.0e-10, axis=-1))
    first, second = levels
    return first.any(axis=-1), second.any(axis=-1), (first & second).any(axis=-1)


def visible(base, g):
    expected = predict(base)
    lo = g[["low86", "low129"]].to_numpy()[:, None, :]
    hi = g[["high86", "high129"]].to_numpy()[:, None, :]
    return np.all((expected >= lo - WIDTH) & (expected <= hi + WIDTH), axis=-1)


def pairs(g):
    phase = np.rint(100 * g.phase.to_numpy()).astype(int)
    choices = []
    for i, j in combinations(range(len(g)), 2):
        if phase[i] // 100 == phase[j] // 100:
            continue
        d = abs(phase[i] - phase[j]) % 100
        sep = min(d, 100 - d)
        if sep <= 15:
            choices.append((sep, i, j))
    left = []
    right = []
    used = set()
    swap = np.arange(len(g))
    for _, i, j in sorted(choices):
        if i in used or j in used:
            continue
        left.append(i)
        right.append(j)
        used.update((i, j))
        swap[i], swap[j] = j, i
    return np.array(left), np.array(right), swap


def assess(base, upper, mapping, model="harmonic"):
    left, right, swap = mapping
    double, triple, target = matched(base, upper, model)
    opposite = matched(base, upper, "mirror")[2]
    control = matched(base[swap], upper, model)[2]
    difference = target.astype(int) - control.astype(int)
    outcomes = difference[:, left] + difference[:, right]
    wins = (outcomes > 0).sum(axis=1)
    losses = (outcomes < 0).sum(axis=1)
    p = binom.sf(wins - 1, wins + losses, 0.5)
    early, late = np.split(target, [target.shape[1] // 2], axis=1)
    hits = target.sum(axis=1)
    good = (
        (p <= 0.01)
        & (target.mean(axis=1) >= 0.25)
        & (hits > opposite.sum(axis=1))
        & early.any(axis=1)
        & late.any(axis=1)
    )
    return (
        pd.DataFrame(
            {
                "second": double.sum(axis=1),
                "third": triple.sum(axis=1),
                "both": hits,
                "mirror": opposite.sum(axis=1),
                "early": early.sum(axis=1),
                "late": late.sum(axis=1),
                "pairs": len(left),
                "wins": wins,
                "losses": losses,
                "p": p,
                "pass": good,
            }
        ),
        target,
        control,
    )


def array(series):
    peaks = [np.fromstring(s, sep=" ") for s in series]
    width = max(map(len, peaks))
    return np.array(
        [np.pad(p, (0, width - len(p)), constant_values=np.nan) for p in peaks]
    )


def run():
    full = pd.read_csv(HERE / "lines.csv", dtype={"yymmdd": str})
    g = full.dropna(subset=list(BANDS)).reset_index(drop=True)
    base = array(g.SiO43)
    upper = [array(g[band])[None, :, :] for band in BANDS[1:]]
    mapping = pairs(g)
    possible = visible(base, g)
    partner = g.epoch.to_numpy()[mapping[2]]
    epochs = g[["epoch", "yymmdd", "phase"]].copy()
    epochs["partner"] = np.where(partner == g.epoch, 0, partner)
    epochs["within_edges"] = possible.any(axis=1)
    summary = []
    for model in ["harmonic", "gas", "mirror", "rounded"]:
        stat, target, control = assess(base, upper, mapping, model)
        epochs[model] = target[0]
        if model == "harmonic":
            epochs["swapped"] = np.where(epochs.partner > 0, control[0].astype(int), -1)
            epochs["second"] = matched(base, upper)[0][0]
            epochs["third"] = matched(base, upper)[1][0]
        summary.append({"model": model, **stat.iloc[0].to_dict()})
    rng = np.random.default_rng(50326)
    choice = rng.integers(np.isfinite(base).sum(axis=1), size=(TRIALS, len(g)))
    perturbation = rng.normal(size=(*choice.shape, 2))
    hits = []
    for kind, spread, edges in [
        ("harmonic", 0.1, False),
        ("harmonic", 0.4, False),
        ("harmonic", 0.1, True),
        ("gas", 0.1, False),
    ]:
        v = base[np.arange(len(g)), choice]
        if edges:
            v = np.where(possible[np.arange(len(g)), choice], v, np.nan)
        y = np.round(predict(v, kind) + spread * perturbation, 1)
        simulated = [
            np.concatenate(
                (np.broadcast_to(line, (TRIALS, *line.shape[1:])), y[:, :, j, None]),
                axis=-1,
            )
            for j, line in enumerate(upper)
        ]
        s, _, _ = assess(base, simulated, mapping)
        hits.append(
            {
                "inject": kind,
                "scatter": spread,
                "edges": edges,
                "trials": TRIALS,
                "median_added": np.median(np.isfinite(v).sum(axis=1)),
                "median_visible": s.both.median(),
                "median_wins": s.wins.median(),
                "pass": s["pass"].sum(),
            }
        )
    for filename, table in [
        ("epochs", epochs),
        ("scores", pd.DataFrame(summary)),
        ("recovery", pd.DataFrame(hits)),
    ]:
        table.to_csv(HERE / (filename + ".csv"), index=False, float_format="%.10g")
        if filename != "epochs":
            print(table.to_string(index=False))
    print(len(g), "complete epochs;", epochs.within_edges.sum(), "within edges")
    print(epochs[epochs.harmonic].to_string(index=False))


if __name__ == "__main__":
    run()
