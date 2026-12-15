"""Offline replay of the locked handedness test, including look-elsewhere controls."""

import csv
import json
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from measure import FRAMES, GRIDS, HERE, WIDTHS

DRAWS = 65535
ALPHA = 0.00625


def save(name, value):
    def plain(obj):
        if isinstance(obj, np.generic):
            return obj.item()
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        raise TypeError(type(obj))

    (HERE / name).write_text(
        json.dumps(value, default=plain, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def unit(x):
    norm = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.divide(x, norm, out=np.zeros_like(x), where=norm != 0)


def contrasts(counts):
    """Integer sums converted to mean advantage, relative to other whole-slot shifts."""
    adv = counts[..., 1].astype(float) / FRAMES
    parts, start = [], 0
    for w in WIDTHS:
        values = adv[..., start : start + 6 * w].reshape(*adv.shape[:-1], 6, w)
        diff = (6 * values - values.sum(axis=-2, keepdims=True)) / 5
        parts.append(diff.reshape(*adv.shape[:-1], 6 * w))
        start += 6 * w
    return np.concatenate(parts, axis=-1)


def frozen(counts, n):
    """Input shape [sources, gates, 64 blocks, 42 grids, 2 counts]."""
    m = len(counts)
    ids = np.arange(m)
    vectors = contrasts(counts).swapaxes(-1, -2)
    per_block = (np.array(n) // 64).reshape(m, 1, 1, 1)
    vectors /= 2 * per_block  # four times the number of rotation pairs
    train = unit(vectors[:, 0, :, :32]).sum(-1)
    chosen = train.argmax(1)
    hold = vectors[ids, :, chosen, 32:]
    raw = counts[ids, :, 32:, chosen, 0].astype(float)
    frames = FRAMES[chosen] * np.array(n) // 2
    rates = 0.5 + raw.sum(-1) / (2 * frames[:, None])
    return {
        "chosen": chosen,
        "train_z": train[ids, chosen],
        "hold": hold,
        "rates": rates,
        "frames": frames,
        "scores": unit(hold).sum(-1),
    }


def sign_draws(rng, shape):
    return (2 * rng.integers(2, size=shape, dtype=np.int8) - 1).astype(float)


def individual_p(hold):
    """Use one bank of random flips for each of the marginal tests."""
    v = unit(hold).reshape(-1, 32)
    obs = v.sum(1)
    rng = np.random.default_rng(261215)
    hits = np.zeros(len(obs), dtype=np.int64)
    for start in range(0, DRAWS, 4096):
        flips = sign_draws(rng, (min(4096, DRAWS - start), 32))
        hits += (flips @ v.T >= obs[None, :] - 1e-12).sum(axis=0)
    return ((1 + hits) / (1 + DRAWS)).reshape(hold.shape[:-1])


def population(hold):
    """Use independent block signs for different targets and the same signs for matched gates."""
    m = len(hold)
    v = unit(hold)
    sums = v.sum(axis=(0, 2))
    hits = np.zeros(2, dtype=int)
    rng = np.random.default_rng(261216)
    for start in range(0, DRAWS, 512):
        flips = sign_draws(rng, (min(512, DRAWS - start), m, 32))
        trial = flips.reshape(len(flips), -1) @ v.transpose(0, 2, 1).reshape(-1, 2)
        hits += (trial >= sums - 1e-12).sum(0)
    loo = (sums[None, :] - v.sum(-1)) / np.sqrt(m - 1)
    return {
        "z": sums / np.sqrt(m),
        "p": (hits + 1) / (DRAWS + 1),
        "leave_one_min": loo.min(0),
        "leave_one_max": loo.max(0),
    }


def screen(run, p, denominator):
    return (
        (p[:, 0] * denominator <= ALPHA)
        & (run["hold"][:, 0].reshape(-1, 2, 16).sum(2) > 0).all(axis=1)
        & (run["rates"][:, 0] > 0.5)
        & (run["scores"][:, 0] > run["scores"][:, 1])
    )


def replay():
    doc = json.loads((HERE / "exposure.json").read_text())
    src = doc["sources"]
    with np.load(HERE / "measurements.npz", allow_pickle=False) as data:
        assert data["names"].tolist() == [r["name"] for r in src]
        counts = data["counts"]
    assert counts.shape == (len(src), 2, 64, 42, 2)
    n = np.array([s["used"] for s in src])
    run = frozen(counts, n)
    p = individual_p(run["hold"])
    pop = population(run["hold"])
    passed = screen(run, p, len(src))
    rows = []
    for i, s in enumerate(src):
        w, o = GRIDS[run["chosen"][i]]
        q = run["hold"][i, 0].reshape(2, 16).mean(1)
        rows.append(
            {
                "name": s["name"],
                "rotations": n[i],
                "slot_bins": w,
                "offset_bins": o,
                "slot_us": 1e6 * w * s["period_s"] / 1024,
                "test_frames": run["frames"][i],
                "training_score": run["train_z"][i],
                "match_on": run["rates"][i, 0],
                "match_off": run["rates"][i, 1],
                "first_contrast": q[0],
                "second_contrast": q[1],
                "score_on": run["scores"][i, 0],
                "score_off": run["scores"][i, 1],
                "p_on": p[i, 0],
                "p_off": p[i, 1],
                "adjusted": min(1.0, p[i, 0] * len(src)),
                "passed": int(passed[i]),
            }
        )
    rows.sort(key=lambda r: (r["p_on"], r["name"]))
    totals = {
        "sources": len(src),
        "excluded": len(doc["excluded"]),
        "rotations": n.sum(),
        "rotation_span_s": sum(r["used"] * r["period_s"] for r in src),
        "validation_frames_per_gate": run["frames"].sum(),
        "mean_match_on_off": run["rates"].mean(0),
        "median_match_on_off": np.median(run["rates"], 0),
        "slots": {str(w): sum(r["slot_bins"] == w for r in rows) for w in WIDTHS},
        "positive_scores_on_off": (run["scores"] > 0).sum(0),
        "raw_p_below_005_on_off": (p < 0.05).sum(0),
        "passes": passed.sum(),
        "strongest": rows[0],
        "population_on_off": pop,
        "population_flag": pop["p"][0] <= ALPHA,
    }
    return rows, totals


if __name__ == "__main__":
    rows, totals = replay()
    with (HERE / "results.csv").open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    save("summary.json", totals)
    print((HERE / "summary.json").read_text())
