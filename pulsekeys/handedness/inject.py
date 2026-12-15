"""Conditional sensitivity of the 42-grid search on real folded polarimetry."""

import argparse
from pathlib import Path

import numpy as np
from evaluate import frozen, individual_p, save, screen
from measure import HERE, W, determinant, reduce_gate, windows


def make_paired(rng, n):
    # A direction and its antipode have equal norm. All six slots are randomized.
    phase = int(rng.integers(6))
    v = rng.normal(size=(n, W, 3))
    v /= np.linalg.norm(v, axis=-1, keepdims=True)
    coded = v.copy()
    k = (W - phase) // 6
    frame = coded[:, phase : phase + 6 * k].reshape(n, k, 2, 3, 3)
    assert np.shares_memory(coded, frame)
    goal = 2 * rng.integers(2, size=(n, k, 1)) - 1
    sign = np.sign(determinant(frame[..., 0, :], frame[..., 1, :], frame[..., 2, :]))
    frame[..., 2, :] *= (goal * sign)[..., None]
    assert np.all(np.sign(np.linalg.det(frame)) == goal)
    return phase, (v, coded)


def synthesize(cache):
    import json

    from data.census import read_stack

    sources = json.loads((HERE / "exposure.json").read_text())["sources"]
    rng = np.random.default_rng(2026121501)
    records, grids = [], []
    for src in sources[:12]:
        name = src["name"]
        data, meta = read_stack(name, cache)
        n, _, (on, off) = windows(data[:1024], meta)
        scale = np.median(np.linalg.norm(off[: n // 2].astype(float), axis=2))
        comparison = reduce_gate(off)[0]
        for trial in range(4):
            phase, signals = make_paired(rng, n)
            for multiple in (1, 2, 4):
                for kind, field in zip(("independent", "linked"), signals):
                    study, _ = reduce_gate(on + field * (multiple * scale))
                    records.append(
                        {
                            "name": name,
                            "n": n,
                            "multiple": multiple,
                            "trial": trial,
                            "phase": phase,
                            "kind": kind,
                            "scale": float(scale),
                        }
                    )
                    grids.append(np.stack((study, comparison)))
    obs = frozen(np.stack(grids), [s["n"] for s in records])
    np.savez_compressed(
        HERE / "sensitivity.npz",
        hold=obs["hold"],
        chosen=obs["chosen"],
        rates=obs["rates"],
    )
    save("injected.json", records)


def replay():
    import json

    records = json.loads((HERE / "injected.json").read_text())
    m = len(json.loads((HERE / "exposure.json").read_text())["sources"])
    with np.load(HERE / "sensitivity.npz", allow_pickle=False) as f:
        run = {k: f[k] for k in f.files}
    from evaluate import unit

    run["scores"] = unit(run["hold"]).sum(-1)
    p = individual_p(run["hold"])
    found = screen(run, p, m)
    results = []
    for multiple in (1, 2, 4):
        for kind in ("independent", "linked"):
            idx = [
                j
                for j, s in enumerate(records)
                if s["kind"] == kind and s["multiple"] == multiple
            ]
            sync = sum(int(records[j]["phase"] == run["chosen"][j]) for j in idx)
            results.append(
                {
                    "multiple": multiple,
                    "kind": kind,
                    "trials": len(idx),
                    "passes": int(found[idx].sum()),
                    "nominal": int((p[idx, 0] <= 0.05).sum()),
                    "alignment": sync,
                    "mean_rate": float(np.mean(run["rates"][idx, 0])),
                }
            )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cache",
        type=Path,
        help="Rebuild synthetic trials from the original pulse stacks",
    )
    opt = parser.parse_args()
    if opt.cache:
        synthesize(opt.cache)
    scores = replay()
    print(scores)
    save("sensitivity.json", scores)
