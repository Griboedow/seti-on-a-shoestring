"""Learn the second pulse train without touching any of the four contrast gates."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from predict import REFERENCE_PERIOD, TARGET, metrics
from survey import DATA, HERE, controls, intensities, store, table

N = 832
BINS = 1024
K = 32


def record(path):
    with (DATA / path).open(encoding="utf-8-sig", newline="") as stream:
        return next(r for r in csv.DictReader(stream) if r["name"] == TARGET)


def geometry():
    g = record("gates.csv")
    pre = int(g["control_start"])
    starts = [pre, pre + 96, int(g["early_start"]), int(g["late_start"])]
    mask = np.zeros(BINS, dtype=bool)
    for a, b in np.ceil(
        BINS * np.array(json.loads(record("catalog.csv")["off"]))
    ).astype(int):
        mask[np.arange(a, b + (BINS if b < a else 0)) % BINS] = True
    for start in starts:
        assert mask[start : start + 32].all()
        mask[start - 16 : start + 48] = False
    return np.flatnonzero(mask), np.array(starts), float(g["period_s"])


def extract(cache):
    sys.path.insert(0, str(DATA))
    from reduce import decode

    r = record("catalog.csv")
    raw = (cache / (TARGET + ".segment")).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == r["sha256"]
    x, _, _ = decode(r, raw)
    kept, _, _ = geometry()
    return np.ascontiguousarray(x[:N, kept])


def frequency(x, kept, p):
    harmonics = np.arange(1, 17)
    grid = 1 / REFERENCE_PERIOD + np.linspace(-0.0005, 0.0005, 201)
    t = p * np.arange(len(x))
    within = (kept + 0.5) / BINS * p
    weights = np.exp(2j * np.pi * np.outer(within, harmonics) / REFERENCE_PERIOD)
    local = x @ weights
    power = np.zeros(len(grid))
    for j, k in enumerate(harmonics):
        v = np.exp(2j * np.pi * k * np.outer(grid, t)) @ local[:, j]
        power += np.abs(v) ** 2
    return float(grid[power.argmax()])


def basis(t, f):
    angles = 2 * np.pi * f * t[..., None] * np.arange(1, K + 1)
    return np.concatenate((np.sin(angles), np.cos(angles)), axis=-1)


def fit(x, kept, p, f):
    gram = np.zeros((2 * K, 2 * K))
    rhs = np.zeros(2 * K)
    for i in range(0, len(x), 16):
        t = p * (np.arange(i, i + 16)[:, None] + (kept + 0.5) / BINS)
        mat = basis(t, f)
        mat -= mat.mean(1, keepdims=True)
        a = mat.reshape(-1, 2 * K)
        gram += a.T @ a
        rhs += a.T @ x[i : i + 16].ravel()
    return np.linalg.solve(gram, rhs)


def predict_gates(coeff, starts, p, f, shift):
    # The mean Fourier basis factors into a rotation and a fixed window integral.
    k = np.arange(1, K + 1)
    t = p * np.arange(N)
    base = np.exp(2j * np.pi * np.outer(f * t + shift, k))
    within = p * (starts[:, None] + np.arange(32) + 0.5) / BINS
    kernel = np.exp(2j * np.pi * f * within[..., None] * k).mean(1)
    pred = np.real((base * (coeff[K:] - 1j * coeff[:K])) @ kernel.T)
    # Verify the analytic integration with direct sums of all 32 native bins.
    for i in (0, 413, N - 1):
        direct = (basis(t[i] + within + shift / f, f) @ coeff).mean(1)
        np.testing.assert_allclose(pred[i], direct, atol=1e-10, rtol=0.0)
    return pred[:, ::2] - pred[:, 1::2]


def run(archive):
    kept, starts, period = geometry()
    assert archive.shape == (N, len(kept))
    x = archive.astype(float)
    x -= x.mean(1, keepdims=True)
    f = frequency(x, kept, period)
    coeff = fit(x, kept, period, f)
    prediction = predict_gates(coeff, starts, period, f, 0.0)
    sham = predict_gates(coeff, starts, period, f, 0.5)
    # The withheld values enter only after the fit and predictions have been made.
    observations = [
        controls()[TARGET][:N],
        intensities(DATA / "windows.npz")[TARGET][:N],
    ]
    report = {
        "name": TARGET,
        "fit_bins_per_turn": len(kept),
        "rotations": N,
        "frequency_Hz": f,
        "period_s": 1 / f,
        "excluded_starts": starts.tolist(),
    }
    rows = [{"rotation": i} for i in range(N)]
    for col, (label, obs) in enumerate(zip(("pre", "post"), observations)):
        pred = prediction[:, col]
        report[label] = {
            "all": metrics(obs, pred),
            "first": metrics(obs[: N // 2], pred[: N // 2]),
            "second": metrics(obs[N // 2 :], pred[N // 2 :]),
            "half_cycle": metrics(obs, sham[:, col]),
        }
        for i, r in enumerate(rows):
            r.update(
                {
                    label: obs[i],
                    label + "_prediction": pred[i],
                    label + "_residual": obs[i] - pred[i],
                    label + "_sham": sham[i, col],
                }
            )
    return rows, report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache",
        type=Path,
        help="Extract the masked training data from the original archive",
    )
    args = parser.parse_args()
    path = HERE / "masked-input.npz"
    if args.cache:
        np.savez_compressed(path, intensity=extract(args.cache))
    with np.load(path, allow_pickle=False) as data:
        rows, report = run(data["intensity"])
    store(HERE / "masked.json", report)
    table(HERE / "masked.csv", rows)
    print(report["fit_bins_per_turn"], report["frequency_Hz"], report["period_s"])
    for label in ("pre", "post"):
        print(label)
        for key, z in report[label].items():
            print(
                key,
                z["correlation"],
                z["variance_removed"],
                z["original"]["z"],
                z["predicted"]["z"],
                z["residual"]["z"],
                z["residual"]["p"],
            )
