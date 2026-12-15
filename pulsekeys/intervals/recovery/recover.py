"""Screen and decode continuous synthetic messages added to measured contrasts."""

import hashlib
import os
import sys
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent / "search"
sys.path.insert(0, str(SEARCH))
sys.dont_write_bytecode = True
import model
import survey

assert Path(model.__file__).resolve() == SEARCH / "model.py"
assert Path(survey.__file__).resolve() == SEARCH / "survey.py"
HEIGHTS = (0.5, 1.0, 1.5, 2.0)
KINDS = ("linked", "permuted")
CUT = 128


def insertions(name, clean):
    """Keep the same events across amplitudes and the same shuffle within a trial."""
    digest = hashlib.sha256(("interval-bits-v1/" + name).encode()).digest()
    rng = np.random.Generator(np.random.PCG64(int.from_bytes(digest[:8], "big")))
    n = len(clean) // 32 * 32
    clean = clean[:n]
    scale = float(1.4826 * np.median(np.abs(clean - np.median(clean))))
    assert 512 <= n <= 992 and np.isfinite(scale) and scale > 0
    rows, signals, labels = [], [], []
    for trial in range(4):
        times, signs = model.events(n, rng)
        convention = 1 if trial % 2 == 0 else -1
        emitted = signs * convention
        shuffled = rng.permutation(emitted)
        for kind, sequence in zip(KINDS, (emitted, shuffled)):
            truth = np.zeros(n, dtype=np.int8)
            truth[times] = sequence
            for height in HEIGHTS:
                signals.append(clean + (height * scale) * truth)
                labels.append(truth)
                rows.append(
                    {
                        "name": name,
                        "rotations": n,
                        "trial": trial,
                        "kind": kind,
                        "height": height,
                        "clean_scale": scale,
                        "convention": convention if kind == "linked" else None,
                    }
                )
    return rows, np.stack(signals), np.stack(labels)


def normalize(x):
    """Estimate location and scale from the central 28, retaining all 32 for decoding."""
    block = x.reshape(len(x), -1, 32)
    central = block[..., 2:30]
    median = np.median(central, axis=-1, keepdims=True)
    scale = 1.4826 * np.median(np.abs(central - median), axis=-1, keepdims=True)
    centered = block - median
    y = np.divide(centered, scale, out=np.zeros_like(centered), where=scale > 0)
    return y.clip(-3, 3).reshape(x.shape)


def viterbi(x):
    """Batch of orientation-corrected series. Return paths and maximum joint log weights."""
    m, n = x.shape
    a, b, c, d, e = [np.full(m, np.log(p)) for p in model.stationary(2, 5)]
    log_prior = np.log(0.5) - 0.5 * model.AMP**2
    choose_short = np.empty((n, m), dtype=bool)
    # State 1 is the only destination reachable from two distinct predecessors.
    for t, value in enumerate((model.AMP * x).T):
        event = a + log_prior
        positive = event + value
        choose_short[t] = positive > c
        a, b, c, d, e = b, np.maximum(c, positive), d, e, event - value
    terminal = np.stack((a, b, c, d, e))
    state = terminal.argmax(axis=0)
    path = np.empty((n, m), dtype=np.int8)
    for t in range(n - 1, -1, -1):
        short = (state == 1) & choose_short[t]
        long = state == 4
        path[t] = short.astype(np.int8) - long.astype(np.int8)
        state = np.where(short | long, 0, state + 1)
    return path.T, terminal.max(axis=0)


def screen(x, pre, count):
    """Apply the survey decision including both controls to a batch on one source."""
    direction = model.contrasts(x)
    other = model.contrasts(x, short=3, long=4)
    physical = None if pre is None else model.signed_test(model.groups(model.contrasts(pre)))["z"]
    rows = []
    for d, control in zip(direction, other):
        grouped = model.groups(d)
        test = model.signed_test(grouped)
        p, z = test["p"], test["z"]
        first, second = survey.split(grouped)
        timing = model.signed_test(model.groups(control))["z"]
        passed = survey.decision(p, z, first, second, timing, physical, count)
        rows.append(
            {
                "p": p,
                "z": z,
                "first_z": first,
                "second_z": second,
                "other_z": timing,
                "pre_z": physical,
                "nominal": int(p <= 0.01),
                "passed": passed,
            }
        )
    return rows


def decode(x, z):
    """Infer a single convention per series, returning signs in the measured coordinates."""
    mapping = np.where(z >= 0, 1, -1).astype(np.int8)
    scaled = normalize(x)
    canonical, _ = viterbi(scaled * mapping[:, None])
    return mapping, canonical * mapping[:, None], np.sign(scaled).astype(np.int8)


def counts(truth, predicted):
    exact = (truth != 0) & (predicted != 0)
    return {
        "true_events": int(np.count_nonzero(truth)),
        "decoded_events": int(np.count_nonzero(predicted)),
        "time_hits": int(exact.sum()),
        "time_sign_hits": int((exact & (truth == predicted)).sum()),
    }


def recover_source(name, clean, pre, count):
    rows, x, labels = insertions(name, clean)
    tested = screen(x, pre, count)
    z = np.array([s["z"] for s in tested])
    mapping, path, supplied = decode(x, z)
    for j, row in enumerate(rows):
        valid = labels[j] != 0
        # A match scores two, a tie one and an error zero.
        known_twice = int((1 + labels[j, valid] * supplied[j, valid]).sum())
        row.update(
            tested[j],
            inferred=int(mapping[j]),
            **counts(labels[j], path[j]),
            supplied_twice=known_twice,
        )
    linked = [j for j, row in enumerate(rows) if row["kind"] == "linked"]
    suffix = x[linked, CUT:]
    suffix_z = np.array([model.signed_test(model.groups(d))["z"] for d in model.contrasts(suffix)])
    refit, after, _ = decode(suffix, suffix_z)
    for i, j in enumerate(linked):
        fields = counts(labels[j, CUT:], after[i])
        rows[j].update(cut_inferred=int(refit[i]), **{"cut_" + k: v for k, v in fields.items()})
    return rows


def metrics(rows, prefix=""):
    def total(key):
        return sum(row[prefix + key] for row in rows)

    n = total("true_events")
    estimated = total("decoded_events")
    hits = total("time_hits")
    correct = total("time_sign_hits")
    return {
        "true_events": n,
        "decoded_events": estimated,
        "time_hits": hits,
        "time_sign_hits": correct,
        "precision": hits / estimated,
        "recall": hits / n,
        "f1": 2 * hits / (n + estimated),
        "time_and_sign": correct / n,
    }


def summarize(rows, n_sources):
    output = []
    for height in HEIGHTS:
        for kind in KINDS:
            selected = [r for r in rows if r["height"] == height and r["kind"] == kind]
            assert len(selected) == 4 * n_sources
            m = metrics(selected)
            row = {
                "height": height,
                "kind": kind,
                "trials": len(selected),
                "nominal": sum(r["nominal"] for r in selected),
                "passes": sum(r["passed"] for r in selected),
                "known_time_sign": sum(r["supplied_twice"] for r in selected)
                / (2 * m["true_events"]),
                "decoding": m,
            }
            if kind == "linked":
                row["orientation_correct"] = sum(r["convention"] == r["inferred"] for r in selected)
                row["cut_orientation_correct"] = sum(
                    r["convention"] == r["cut_inferred"] for r in selected
                )
                row["after_cut"] = metrics(selected, "cut_")
            output.append(row)
    return {
        "eligible": n_sources,
        "source_family_alpha": survey.ALPHA,
        "decoder_amplitude": model.AMP,
        "cut_rotations": CUT,
        "rotations_per_sweep": sum(
            r["rotations"]
            for r in rows
            if r["trial"] == 0 and r["kind"] == "linked" and r["height"] == HEIGHTS[0]
        ),
        "results": output,
    }


def run():
    data = survey.intensities(survey.ARCHIVES["new"])
    pre = survey.controls()
    rows = []
    for name in sorted(data):
        rows.extend(recover_source(name, data[name], pre.get(name), len(data)))
    return rows, summarize(rows, len(data))


if __name__ == "__main__":
    records, report = run()
    survey.table(HERE / "trials.csv", records)
    survey.store(HERE / "summary.json", report)
    print((HERE / "summary.json").read_text())
