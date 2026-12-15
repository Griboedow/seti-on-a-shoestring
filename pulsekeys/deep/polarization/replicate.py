"""Run the frozen handedness test on a separate long-record census."""

import argparse
import csv
import importlib.util
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEEP = HERE.parent
FIRST = DEEP.parent / "handedness"
sys.path.insert(0, str(FIRST))

# Reuse the published grid, gate selection, statistics, randomization and paired
# injections. Only the data path and the width of stored block totals change.
import evaluate
import inject
import measure
import numpy as np

_spec = importlib.util.spec_from_file_location("handedness_checks", FIRST / "verify.py")
checks = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(checks)
for module in (evaluate, inject, measure, checks):
    assert Path(module.__file__).resolve().parent == FIRST

sys.path.insert(0, str(DEEP))
evaluate.HERE = inject.HERE = HERE


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def cohort():
    rows = table(DEEP / "data/sample.csv")
    omitted = {r["name"] for r in table(DEEP.parent / "data/sample.csv")}
    omitted.update(["J0835-4510", "J0953+0755"])
    sample = {r["name"]: r for r in rows}
    assert len(sample) == len(rows) == 80 and not (set(sample) & omitted)
    assert min(int(r["rotations"]) for r in rows) >= 2048
    return sample


def block_totals(series):
    """Apply the original arithmetic to consecutive complete blocks in bounded memory."""
    assert series.shape == (len(series), measure.W, 3) and len(series) % 128 == 0
    size = len(series) // 64
    step = max(1, 2048 // size)
    minimum, maximum = np.full(3, np.inf), np.full(3, -np.inf)
    out = np.empty((64, len(measure.GRIDS), 2), dtype=np.int32)
    ties = 0
    for lo in range(0, 64, step):
        hi = min(64, lo + step)
        x = np.asarray(series[lo * size : hi * size], dtype=np.float64)
        if not np.isfinite(x).all():
            raise measure.Ineligible("invalid or constant Stokes component")
        minimum = np.minimum(minimum, x.min(axis=(0, 1)))
        maximum = np.maximum(maximum, x.max(axis=(0, 1)))
        start = 0
        for width in measure.WIDTHS:
            slots = width * 6
            count = (measure.W // slots - 1) * slots
            h = measure.handed(x, width)
            a, b = h[:, :count], h[:, 3 * width : 3 * width + count]
            raw = a * b
            ties += int((raw == 0).sum())
            delta = (a[::2] - a[1::2]) * (b[::2] - b[1::2])
            for j, v in enumerate([raw, delta]):
                out[lo:hi, start : start + slots, j] = v.reshape(hi - lo, -1, slots).sum(
                    1, dtype=np.int32
                )
            start += slots
    if (maximum == minimum).any():
        raise measure.Ineligible("invalid or constant Stokes component")
    if ties == len(series) * sum(measure.FRAMES):
        raise measure.Ineligible("no nondegenerate triples")
    return out, ties


# The injection routine imports its reducer by name from the original module.
inject.reduce_gate = block_totals


def buffered_gates(cube, n, gates):
    """Stream contiguous rows once instead of faulting two strided windows per profile."""
    assert cube.flags.c_contiguous
    data = np.empty((2, n, measure.W, 3), dtype=cube.dtype)
    with Path(cube.filename).open("rb") as stream:
        stream.seek(cube.offset)
        for start in range(0, n, 2048):
            end = min(start + 2048, n)
            count = (end - start) * 4 * 1024
            chunk = np.fromfile(stream, dtype=cube.dtype, count=count).reshape(-1, 4, 1024)
            for gate, first in enumerate(gates):
                data[gate, start:end] = chunk[:, 1:, first : first + measure.W].swapaxes(1, 2)
    return data


def extract_one(name, cache):
    from data import census

    assert Path(census.__file__).resolve().parent == DEEP / "data"
    cube, meta = census.read_stack(name, cache)
    n, gates, series = measure.windows(cube, meta)
    if isinstance(cube, np.memmap):
        series = buffered_gates(cube, n, gates)
    c, t = zip(*(block_totals(x) for x in series))
    return {
        "name": name,
        "rotations": len(cube),
        "used": n,
        "on": gates[0],
        "off": gates[1],
        "period_s": float(meta["period_s"]),
        "ties_on": t[0],
        "ties_off": t[1],
    }, np.stack(c)


def extract(cache, watch=False):
    from data.census import available

    sample = cohort()
    done = {}
    catalog = DEEP / "data/catalog.csv"
    while True:
        valid = set(available(cache))
        assert valid <= sample.keys()
        for name in sorted(valid - done.keys()):
            try:
                done[name] = extract_one(name, cache)
            except measure.Ineligible as exc:
                done[name] = ({"name": name, "reason": str(exc)}, None)
            print("Reduced", len(done), name, flush=True)
        if catalog.exists():
            records = table(catalog)
            if len(records) == len(sample):
                assert set(sample) == {s["name"] for s in records}
                expected = {s["name"] for s in records if s["status"] == "ok"}
                if done.keys() == expected:
                    break
        if not watch:
            raise RuntimeError("Run the deep census first or use --watch while it validates")
        time.sleep(3)
    metadata, arrays, skipped = [], [], []
    for name in sorted(sample):
        row, c = done.get(
            name, ({"name": name, "reason": "unavailable or rejected in shared census"}, None)
        )
        if c is None:
            skipped.append(row)
        else:
            assert row["rotations"] == int(sample[name]["rotations"])
            metadata.append(row)
            arrays.append(c)
    np.savez_compressed(
        HERE / "measurements.npz",
        counts=np.stack(arrays),
        names=np.array([r["name"] for r in metadata]),
    )
    evaluate.save("exposure.json", {"sources": metadata, "excluded": skipped})


def stability(rows):
    """Post hoc description of the same validation blocks, without a new search or p-value."""
    name = "J1836-1324"
    row = next(r for r in rows if r["name"] == name)
    width, offset = row["slot_bins"], row["offset_bins"]
    chosen = measure.GRIDS.index((width, offset))
    family = [
        j for j, (w, o) in enumerate(measure.GRIDS) if w == width and o % width == offset % width
    ]
    assert len(family) == 6 and chosen in family
    with np.load(HERE / "measurements.npz", allow_pickle=False) as data:
        counts = data["counts"][data["names"].tolist().index(name), :, 32:, :, 1].astype(np.int64)
    # Keep exact zeros when comparing the selected packet phase to the other five.
    numerators = 6 * counts[:, :, chosen] - counts[:, :, family].sum(-1)
    block_size = int(row["rotations"]) // 64
    values = numerators / (5 * measure.FRAMES[chosen] * 2 * block_size)
    result = {
        "name": name,
        "analysis": "post hoc description at the original training grid",
        "slot_bins": width,
        "offset_bins": offset,
        "rotations_per_block": block_size,
        "mean_contrast_on_minus_off": (values[0] - values[1]).mean(),
    }
    for gate, vector in zip(("on", "off"), values):
        complete = evaluate.unit(vector).sum()
        np.testing.assert_allclose(complete, row[f"score_{gate}"], atol=1e-12)
        dropped = np.array([evaluate.unit(np.delete(vector, i)).sum() for i in range(32)])
        quarters = vector.reshape(2, 16).mean(1)
        if gate == "on":
            np.testing.assert_allclose(quarters, [row["first_contrast"], row["second_contrast"]])
        result[gate] = {
            "positive": (vector > 0).sum(),
            "zero": (vector == 0).sum(),
            "negative": (vector < 0).sum(),
            "mean_contrast": vector.mean(),
            "quarter_contrasts": quarters,
            "score": complete,
            "leave_one_block_min": dropped.min(),
            "leave_one_block_max": dropped.max(),
        }
    return result


def score():
    rows, totals = evaluate.replay()
    with (HERE / "results.csv").open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    evaluate.save("summary.json", totals)
    evaluate.save("stability.json", stability(rows))
    print((HERE / "summary.json").read_text(), flush=True)


def self_test():
    checks.self_test()
    rng = np.random.default_rng(20261216)
    # Force multiple reads and a final partial group of complete blocks.
    x = rng.normal(size=(5248, 96, 3)).astype(np.float32)
    x[:8] = 0.0
    c, n = block_totals(x)
    prior, ties = measure.reduce_gate(x)
    assert c.dtype == np.int32 and n == ties
    np.testing.assert_array_equal(c, prior)
    for j in (0, 9, 41):
        np.testing.assert_array_equal(checks.reference(x.astype(float), *measure.GRIDS[j]), c[:, j])
    print("Chunked 32-bit counts match the original reducer including ties.")


def compare(found, saved):
    if isinstance(saved, dict):
        assert found.keys() == saved.keys()
        for key in saved:
            compare(found[key], saved[key])
    elif isinstance(saved, list):
        assert len(found) == len(saved)
        for a, b in zip(found, saved):
            compare(a, b)
    elif isinstance(saved, str):
        assert found == saved
    else:
        np.testing.assert_allclose(found, saved, atol=1e-10, rtol=1e-10)


def verify():
    self_test()
    doc = json.loads((HERE / "exposure.json").read_text())
    sample = cohort()
    catalog = {r["name"]: r for r in table(DEEP / "data/catalog.csv")}
    entries = doc["sources"] + doc["excluded"]
    assert {e["name"] for e in entries} == sample.keys() == catalog.keys()
    assert len(entries) == len(sample)
    for e in doc["sources"]:
        info = catalog[e["name"]]
        assert info["status"] == "ok" and int(info["rotations"]) == e["rotations"]
        assert e["used"] == e["rotations"] // 128 * 128
        meta = {"windows": {k: json.loads(info[k]) for k in ("on", "off")}}
        assert measure.select_gates(meta) == (e["on"], e["off"])
    with np.load(HERE / "measurements.npz", allow_pickle=False) as f:
        counts = f["counts"]
        assert counts.dtype == np.int32
        limits = np.array([r["used"] // 64 for r in doc["sources"]])[:, None, None, None, None]
        limits = limits * measure.FRAMES[None, None, None, :, None] * np.array([1, 2])
        assert (np.abs(counts) <= limits).all()
    rows, totals = evaluate.replay()
    compare(totals, json.loads((HERE / "summary.json").read_text()))
    compare(stability(rows), json.loads((HERE / "stability.json").read_text()))
    saved = table(HERE / "results.csv")
    assert len(rows) == len(saved)
    for row, expected in zip(rows, saved):
        assert row["name"] == expected["name"] and row.keys() == expected.keys()
        for key in row.keys() - {"name"}:
            compare(row[key], float(expected[key]))
    compare(inject.replay(), json.loads((HERE / "sensitivity.json").read_text()))
    assert len(json.loads((HERE / "injected.json").read_text())) == 12 * 4 * 3 * 2
    print("Replayed", len(rows), "pulsars and all paired injections.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("test", "reduce", "score", "inject", "verify", "all"))
    parser.add_argument("--cache", type=Path, default=DEEP / "scratch/meer")
    parser.add_argument(
        "--watch", action="store_true", help="Reduce validated stacks as the download proceeds."
    )
    args = parser.parse_args()
    if args.action == "test":
        self_test()
    if args.action in ("reduce", "all"):
        extract(args.cache, args.watch)
    if args.action in ("score", "all"):
        score()
    if args.action in ("inject", "all"):
        inject.synthesize(args.cache)
        trial_results = inject.replay()
        evaluate.save("sensitivity.json", trial_results)
        print(trial_results, flush=True)
    if args.action in ("verify", "all"):
        verify()
