"""Extract and retain only four Stokes I gate means per complete rotation."""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))


def choose_gates(windows):
    """Use metadata alone. Return four disjoint half-open gate ranges."""
    nbin = 1024
    a, b = next(
        (
            (l, r)
            for l, r in np.ceil(np.asarray(windows["on"]) * nbin).astype(int)
            if 0 <= l < r <= nbin
        ),
        (0, 0),
    )
    if b <= a:
        raise ValueError("no_nonwrapping_main_gate")
    off = np.zeros(nbin, dtype=bool)
    for left, right in np.ceil(np.asarray(windows["off"]) * nbin).astype(int):
        if right < left:
            right += nbin
        off[np.arange(left, right) % nbin] = True
    off[a:b] = False
    bad = np.r_[0, (~off).cumsum()]
    base = np.arange(max(a - 64 + 1, 0))
    base = base[bad[base + 64] == bad[base]]
    if not len(base):
        raise ValueError("no_baseline_before_pulse")
    start = int(base[np.argmin(abs(base - 64))])
    post = np.arange(b + 16, nbin - 128 + 1)
    post = post[(bad[post + 32] == bad[post]) & (bad[post + 128] == bad[post + 96])]
    if not len(post):
        raise ValueError("no_valid_response_pair")
    early = int(post[np.argmin(abs(post - (b + 64)))])
    return [(int(a), int(b)), (start, start + 64), (early, early + 32), (early + 96, early + 128)]


def reduce(name, cache):
    from data.census import read_stack

    if name in {"J0835-4510", "J0953+0755"}:
        raise ValueError("pilot_in_census")
    cube, meta = read_stack(name, cache)
    assert cube.shape == (meta["npulses"], 4, 1024)
    assert name == meta["psr"]["name"]
    row = {
        "name": name,
        "utc": meta["input_data"]["utc"],
        "period_s": meta["period_s"],
        "available": len(cube),
        "status": "eligible",
    }
    H = len(cube) // 128 * 32
    if H < 128:
        return dict(row, status="fewer_than_512_rotations"), None
    try:
        gates = choose_gates(meta["windows"])
    except ValueError as exc:
        return dict(row, status=str(exc)), None
    for label, (a, b) in zip(["pulse", "baseline", "early", "late"], gates):
        row[label + "_start"] = a
        row[label + "_stop"] = b
    data = np.column_stack([cube[:, 0, l:r].mean(1, dtype=np.float64) for l, r in gates])
    if not np.isfinite(data).all():
        return dict(row, status="nonfinite_gate"), None
    d = data[: 2 * H, 2] - data[: 2 * H, 3]
    if np.median(abs(d - np.median(d))) <= 0:
        return dict(row, status="zero_training_MAD"), None
    return row, data


def write_outputs(rows, arrays):
    fields = ["name", "utc", "period_s", "available", "status"]
    fields.extend(
        a + "_" + b for a in ["pulse", "baseline", "early", "late"] for b in ["start", "stop"]
    )
    with (HERE / "gates.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed(HERE / "windows.npz", **arrays)


def main():
    from data.census import available

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="Local MeerKAT archive cache")
    parser.add_argument("--resume", action="store_true", help="Reuse already reduced sources")
    args = parser.parse_args()
    prior, kept = {}, {}
    if args.resume and (HERE / "gates.csv").exists() and (HERE / "windows.npz").exists():
        with (HERE / "gates.csv").open(encoding="utf-8") as f:
            prior = {row["name"]: row for row in csv.DictReader(f)}
        with np.load(HERE / "windows.npz", allow_pickle=False) as a:
            kept = {key: a[key] for key in a.files}
    rows, arrays = [], {}
    for name in sorted(available(args.cache)):
        if name in prior and (prior[name]["status"] != "eligible" or name in kept):
            row, a = prior[name], kept.get(name)
        else:
            row, a = reduce(name, args.cache)
        rows.append(row)
        if a is not None:
            arrays[name] = a
        if len(rows) % 25 == 0:
            print(len(rows), len(arrays), "eligible", flush=True)
    if not rows:
        raise RuntimeError("No complete census stacks found")
    write_outputs(rows, arrays)
    print("Census:", len(rows), "eligible:", len(arrays))


if __name__ == "__main__":
    main()
