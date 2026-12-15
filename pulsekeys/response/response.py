"""Run the frozen four-spin test and paired injections on retained pulse windows."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 20261215
SHIFTS = 49999
TRIALS = 8
ALPHA = 0.0125


def designs(e):
    """Gather complete 32-spin blocks for all legal frame offsets."""
    idx = np.arange((len(e) // 32 - 1) * 32).reshape(1, -1, 8, 4)
    q = idx + np.arange(32)[:, None, None, None]
    v = e[q]
    key = np.sign((v[..., 1] - v[..., 0]) * (v[..., 3] - v[..., 2]))
    return q[..., 3], key


def cosine(products):
    odd, even = products[..., ::2].sum(-1), products[..., 1::2].sum(-1)
    dot = (odd * even).sum(-1)
    norm = np.sqrt((odd * odd).sum(-1) * (even * even).sum(-1))
    return np.divide(dot, norm, out=np.zeros_like(dot), where=norm != 0)


def parts(a):
    H = len(a) // 128 * 32
    assert H >= 128
    pulse, base, early, late = a[: 4 * H].T
    e, d = pulse - base, early - late
    center = np.median(d[: 2 * H])
    noise = 1.4826 * np.median(abs(d[: 2 * H] - center))
    assert noise > 0
    bounds = [slice(0, 2 * H), slice(2 * H, 3 * H), slice(3 * H, 4 * H)]
    return [designs(e[b]) for b in bounds], [(d[b] - center) / noise for b in bounds], noise


def shifted(d, design, phase):
    idx, key = (v[phase] for v in design)
    obs = d[idx] * key
    agree = (obs[..., ::2].sum(-1) * obs[..., 1::2].sum(-1) > 0).sum()
    idx = idx[None, ...] + np.arange(len(d))[:, None, None]
    # The longest stack in the sample has fewer than 1600 rotations.
    return cosine(d[idx % len(d)] * key), int(agree)


def exact_tail(x, y):
    """Upper rank of the unshifted mean among every ordered pair of shifts."""
    cut = x[0] + y[0] - 2e-12
    above = len(y) - np.searchsorted(np.sort(y), cut - x)
    return float(above.sum() / (len(x) * len(y)))


def evaluate(models, d):
    fit, a, b = [v.clip(-4.0, 4.0) for v in d]
    train = cosine(fit[models[0][0]] * models[0][1])
    phase = int(train.argmax())
    x, nx = shifted(a, models[1], phase)
    y, ny = shifted(b, models[2], phase)
    p = exact_tail(x, y)
    return {
        "phase": phase,
        "fit": float(train[phase]),
        "first": float(x[0]),
        "second": float(y[0]),
        "score": float((x[0] + y[0]) / 2),
        "matches": nx + ny,
        "shift_p": p,
    }, (x, y)


def center(x, y):
    """Null-standardized sum of two section scores. Factor of two cancels."""
    norm = np.sqrt(x.var() + y.var())
    if norm < 1e-14:
        return np.zeros_like(x), np.zeros_like(y)
    return (x - x.mean()) / norm, (y - y.mean()) / norm


def significant(s, n, alpha):
    return int(s["first"] > 0 and s["second"] > 0 and s["shift_p"] * n <= alpha)


def injections(name, models, clean, count):
    seed = int.from_bytes(hashlib.sha256(f"{SEED}/{name}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    for trial in range(TRIALS):
        offset = int(rng.integers(32))
        patterns = []
        for idx, key in models:
            block = rng.choice([-1, 1], size=(len(idx[offset]), 1))
            independent = rng.choice([-1, 1], size=key[offset].shape)
            patterns.append((idx[offset], block * key[offset], block * independent))
        for amp in (0.5, 1.0):
            for j, kind in enumerate(("linked", "unrelated"), start=1):
                d = [v.copy() for v in clean]
                for part, pattern in zip(d, patterns):
                    part[pattern[0]] += amp * pattern[j]
                result, shifts = evaluate(models, d)
                u, v = center(*shifts)
                yield {
                    "name": name,
                    "trial": trial,
                    "amplitude": amp,
                    "key": kind,
                    "planted": offset,
                    "selected": result["phase"],
                    "first": result["first"],
                    "second": result["second"],
                    "z": float(u[0] + v[0]),
                    "shift_p": result["shift_p"],
                    "nominal": int(result["shift_p"] <= 0.05),
                    "study_pass": significant(result, count, ALPHA),
                }


def write(rows, path):
    with path.open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def population_recovery(names, shifts, trials, null):
    """Approximate conditional recovery with a fixed unmodified threshold."""
    simulations = 2000
    rng = np.random.default_rng(SEED + 1)
    n = len(names)
    lookup = {name: j for j, name in enumerate(names)}
    lib = np.full((2, 2, n, TRIALS), np.nan)
    for r in trials:
        i = (0.5, 1.0).index(r["amplitude"])
        j = ("linked", "unrelated").index(r["key"])
        lib[i, j, lookup[r["name"]], r["trial"]] = r["z"]
    assert np.isfinite(lib).all()
    ref = np.sort(null)
    results = []
    for fraction in (0.05, 0.20):
        k = max(1, int(np.floor(n * fraction + 0.5)))
        # Every row is a sorted uniform subset of k different sources.
        treated = np.sort(
            np.argpartition(rng.random((simulations, n)), k - 1, axis=1)[:, :k], axis=1
        )
        trial = rng.integers(TRIALS, size=(simulations, k))
        other = np.empty((simulations, n))
        for t, (u, v) in enumerate(shifts):
            other[:, t] = (
                u[rng.integers(len(u), size=simulations)]
                + v[rng.integers(len(v), size=simulations)]
            )
        other[np.arange(simulations)[:, None], treated] = 0
        baseline = other.sum(1)
        for i, amp in enumerate((0.5, 1.0)):
            for j, kind in enumerate(("linked", "unrelated")):
                combined = baseline + lib[i, j, treated, trial].sum(1)
                tails = 1 + len(ref) - np.searchsorted(ref, combined - 1e-12)
                hits = int(np.sum(tails / (len(ref) + 1) <= ALPHA))
                results.append(
                    {
                        "fraction": fraction,
                        "treated": k,
                        "amplitude": amp,
                        "key": kind,
                        "draws": simulations,
                        "detections": hits,
                        "recovery": hits / simulations,
                        "median_stat": float(np.median(combined) / np.sqrt(n)),
                    }
                )
    return results


def run(arrays, out):
    names = sorted(arrays)
    n = len(names)
    assert n > 0
    rng = np.random.default_rng(SEED)
    scores, trials, shifts = [], [], []
    null = np.zeros(SHIFTS)
    for name in names:
        a = arrays[name]
        models, clean, noise = parts(a)
        result, (x, y) = evaluate(models, clean)
        u, v = center(x, y)
        shifts.append((u, v))
        H = len(x)
        null += u[rng.integers(H, size=SHIFTS)] + v[rng.integers(H, size=SHIFTS)]
        scores.append(
            dict(
                name=name,
                available=len(a),
                used=4 * H,
                fit_rotations=2 * H,
                validation_blocks=2 * (H // 32 - 1),
                noise_scale=float(noise),
                **result,
                shift_pairs=H**2,
                adjusted_p=min(1.0, n * result["shift_p"]),
                lead=significant(result, n, ALPHA),
                z=float(u[0] + v[0]),
                earlier_z=float(u[-1] + v[-1]),
            )
        )
        trials.extend(injections(name, models, clean, n))
        if len(scores) % 40 == 0:
            print("Scored", len(scores), "of", n, flush=True)

    def population(field):
        obs = sum(s[field] for s in scores)
        return {
            "statistic": float(obs / np.sqrt(n)),
            "shift_p": float((1 + (null >= obs - 1e-12).sum()) / (1 + SHIFTS)),
        }

    summary = {
        "eligible": n,
        "available": sum(s["available"] for s in scores),
        "used": sum(s["used"] for s in scores),
        "scored_at_chosen_offset": sum(s["used"] - 96 for s in scores),
        "validation_rotations": sum(32 * s["validation_blocks"] for s in scores),
        "validation_blocks": sum(s["validation_blocks"] for s in scores),
        "sign_matches": sum(s["matches"] for s in scores),
        "population": population("z"),
        "earlier_control": population("earlier_z"),
        "population_draws": SHIFTS,
        "min_source_p": min(s["shift_p"] for s in scores),
        "min_adjusted_p": min(s["adjusted_p"] for s in scores),
        "leads": [s["name"] for s in scores if s["lead"]],
        "injections": [],
    }
    for amp in (0.5, 1.0):
        for kind in ("linked", "unrelated"):
            subset = [s for s in trials if s["amplitude"] == amp and s["key"] == kind]
            summary["injections"].append(
                {
                    "amplitude": amp,
                    "key": kind,
                    "trials": len(subset),
                    "nominal": sum(s["nominal"] for s in subset),
                    "study_pass": sum(s["study_pass"] for s in subset),
                }
            )
    summary["population_injections"] = population_recovery(names, shifts, trials, null)
    out.mkdir(exist_ok=True, parents=True)
    write(scores, out / "scores.csv")
    write(trials, out / "injections.csv")
    text = json.dumps(summary, indent=2)
    (out / "summary.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    with np.load(HERE / "windows.npz", allow_pickle=False) as arrays:
        run(arrays, args.out)
