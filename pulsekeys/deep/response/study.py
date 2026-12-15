"""Run the long-record predictions and paired signal-recovery experiment."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from receiver import METHODS, directions, evaluate, robust

HERE = Path(__file__).resolve().parent
DRAWS = 49_999
TRIALS = 8
SIMULATIONS = 2_000
LENGTHS = {"prefix": 1024, "full": None}


def table(path, items):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(items[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def threshold(row, n, alpha):
    return int(row["first"] > 0 and row["second"] > 0 and row["shift_p"] * n <= alpha)


def measurements(a):
    pulse, base, early, late = a.T
    return pulse - base, early - late


def scale(d, method):
    sections = METHODS[method][0]
    h = len(d) // (32 * sections) * 32
    return robust(d[: (sections - 2) * h])[1]


def injections(name, a):
    """Use one planted sequence for both receivers and both durations."""
    seed = int.from_bytes(
        hashlib.sha256(("long-pulse-v1/" + name).encode()).digest()[:8], "big"
    )
    rng = np.random.default_rng(seed)
    e, d = measurements(a)
    unit = scale(d, "replication")
    for trial in range(TRIALS):
        offset = int(rng.integers(32))
        end = offset + 32 * ((len(e) - offset) // 32)
        key = directions(e[offset:end].reshape(-1, 8, 4))
        bits = rng.choice([-1, 1], size=(len(key), 1))
        unrelated = rng.choice([-1, 1], size=key.shape)
        for amp in (0.5, 1.0):
            for kind, pattern in (("linked", key), ("unrelated", unrelated)):
                perturbed = d.copy()
                perturbed[offset + 3 : end : 4] += (amp * unit * bits * pattern).ravel()
                yield trial, offset, amp, kind, e, perturbed


def population(results, method):
    rng = np.random.default_rng(METHODS[method][2])
    null = np.zeros(DRAWS)
    for result in results:
        u, v = result.shifts
        null += (
            u[rng.integers(len(u), size=DRAWS)] + v[rng.integers(len(v), size=DRAWS)]
        )
    n = len(results)
    out = {}
    for field in ("z", "earlier_z", "masked_z"):
        values = np.array([s.row[field] for s in results])
        total = float(values.sum())
        stats = {"stat": total / np.sqrt(n)}
        if field != "masked_z":
            stats["p"] = (1 + int((null >= total - 1e-12).sum())) / (1 + DRAWS)
        if field == "z":
            removed = (total - values) / np.sqrt(n - 1)
            stats.update(
                leave_one_min=float(removed.min()), leave_one_max=float(removed.max())
            )
        out[field] = stats
    return out, np.sort(null)


def populations(names, results, null, trials, alpha):
    """Pair the same subsets and trial numbers across methods and exposures."""
    n = len(names)
    index = {name: j for j, name in enumerate(names)}
    lib = np.full((2, 2, n, TRIALS), np.nan)
    for row in trials:
        i = int(row["amplitude"] == 1)
        j = int(row["key"] == "unrelated")
        lib[i, j, index[row["name"]], row["trial"]] = row["z"]
    assert np.isfinite(lib).all()
    summary = []
    for fraction in (0.05, 0.20):
        k = max(1, int(n * fraction + 0.5))
        rng = np.random.default_rng(1284000 + k)
        subset = np.sort(
            np.argpartition(rng.random((SIMULATIONS, n)), k - 1, axis=1)[:, :k], axis=1
        )
        trial = rng.integers(TRIALS, size=(SIMULATIONS, k))
        other = np.empty((SIMULATIONS, n))
        for t, r in enumerate(results):
            u, v = r.shifts
            other[:, t] = (
                u[rng.integers(len(u), size=SIMULATIONS)]
                + v[rng.integers(len(v), size=SIMULATIONS)]
            )
        other[np.arange(SIMULATIONS)[:, None], subset] = 0
        baseline = other.sum(1)
        for i, amp in enumerate((0.5, 1.0)):
            for j, kind in enumerate(("linked", "unrelated")):
                combined = baseline + lib[i, j, subset, trial].sum(1)
                tails = 1 + len(null) - np.searchsorted(null, combined - 1e-12)
                hits = int(np.sum(tails / (len(null) + 1) <= alpha))
                summary.append(
                    {
                        "treated": k,
                        "amplitude": amp,
                        "key": kind,
                        "detections": hits,
                        "draws": SIMULATIONS,
                        "fraction": hits / SIMULATIONS,
                    }
                )
    return summary


def eligible(arrays, method):
    names, missing = [], []
    for name in sorted(arrays):
        _, d = measurements(arrays[name])
        if scale(d, method) <= 0:
            missing.append(name)
        else:
            names.append(name)
    return names, missing


def analyze(arrays, method, duration, observed, trials, simulate):
    stop = LENGTHS[duration]
    alpha = METHODS[method][1]
    names, missing = eligible(arrays, method)
    n = len(names)
    cases, scores, library = [], [], []
    for i, name in enumerate(names):
        a = arrays[name]
        e, d = measurements(a[:stop])
        clean = evaluate(e, d, method, True)
        row = clean.row
        cases.append(clean)
        scores.append(
            dict(
                name=name,
                method=method,
                available=len(d),
                **row,
                adjusted_p=min(1.0, n * row["shift_p"]),
                lead=threshold(row, n, alpha),
            )
        )
        if not simulate:
            continue
        for trial, offset, amp, kind, e, injected in injections(name, a):
            r = evaluate(e[:stop], injected[:stop], method).row
            library.append(
                {
                    "name": name,
                    "method": method,
                    "duration": duration,
                    "trial": trial,
                    "amplitude": amp,
                    "key": kind,
                    "planted": offset,
                    "selected": r["phase"],
                    "z": r["z"],
                    "shift_p": r["shift_p"],
                    "positive": int(r["first"] > 0 and r["second"] > 0),
                    "passed": threshold(r, n, alpha),
                }
            )
        if (i + 1) % 20 == 0:
            print(method, duration, i + 1, "of", n, flush=True)
    stats, null = population(cases, method)
    if duration == "full":
        observed.extend(scores)
    trials.extend(library)
    strongest = min(scores, key=lambda x: x["shift_p"])
    info = dict(
        eligible=n,
        zero_mad=missing,
        threshold=alpha,
        available=sum(r["available"] for r in scores),
        used=sum(r["used"] for r in scores),
        validation_rotations=32 * sum(r["validation_blocks"] for r in scores),
        matches=sum(r["matches"] for r in scores),
        blocks=sum(r["validation_blocks"] for r in scores),
        **stats,
        best=strongest["name"],
        best_p=strongest["shift_p"],
        best_adjusted=strongest["adjusted_p"],
        leads=[r["name"] for r in scores if r["lead"]],
    )
    if simulate:
        info["individual_recovery"] = []
        for amp in (0.5, 1.0):
            for kind in ("linked", "unrelated"):
                subset = [
                    r for r in library if r["amplitude"] == amp and r["key"] == kind
                ]
                info["individual_recovery"].append(
                    {
                        "amplitude": amp,
                        "key": kind,
                        "detections": sum(r["passed"] for r in subset),
                        "trials": len(subset),
                        "nominal": sum(r["shift_p"] <= 0.05 for r in subset),
                    }
                )
        info["population_recovery"] = populations(names, cases, null, library, alpha)
    if duration == "full":
        print(
            method,
            "population",
            stats,
            "best",
            strongest["name"],
            strongest["adjusted_p"],
            flush=True,
        )
    return info


def run(arrays, out, simulate=True):
    observed, trials, report = [], [], {}
    for method in METHODS:
        report[method] = {}
        for duration in ("full", "prefix") if simulate else ("full",):
            info = analyze(arrays, method, duration, observed, trials, simulate)
            if duration == "prefix":
                # Prefix scores are for power calibration only.
                info = {
                    k: info[k]
                    for k in ("eligible", "individual_recovery", "population_recovery")
                }
            report[method][duration] = info
    if not simulate:
        return observed, report
    out.mkdir(exist_ok=True, parents=True)
    table(out / "scores.csv", observed)
    table(out / "injections.csv", trials)
    (out / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return observed, report


def load():
    with np.load(HERE / "windows.npz", allow_pickle=False) as data:
        return {name: data[name] for name in data.files}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument(
        "--observed-only",
        action="store_true",
        help="Print the primary scores without saving",
    )
    args = parser.parse_args()
    run(load(), args.out, not args.observed_only)
