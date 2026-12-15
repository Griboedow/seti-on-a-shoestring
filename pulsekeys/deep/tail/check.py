"""Evaluate the fixed polarization phase on the unused 110-rotation tail."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SAMPLE = HERE.parent / "polarization"
NAME = "J1836-1324"
GATES = (497, 0)
GRID = 1 + np.arange(6) * 4
SIGNS = 1 - 2 * ((np.arange(2048)[:, None] >> np.arange(11)) & 1)


def check_plan():
    info = json.loads((SAMPLE / "exposure.json").read_text(encoding="utf-8"))
    row = next(r for r in info["sources"] if r["name"] == NAME)
    assert (row["used"], row["rotations"], row["on"], row["off"]) == (
        2176,
        2286,
        *GATES,
    )
    with (SAMPLE / "results.csv").open(newline="", encoding="utf-8") as f:
        best = min(csv.DictReader(f), key=lambda r: float(r["p_on"]))
    assert best["name"] == NAME
    assert (int(best["slot_bins"]), int(best["offset_bins"])) == (4, 1)


def counts(x):
    assert x.shape == (110, 96, 3) and np.isfinite(x).all()
    # Frame, triple, vector, native bin, Stokes component.
    triples = np.stack(
        [x[:, i : i + 72].reshape(110, 3, 2, 3, 4, 3).sum(4) for i in GRID]
    )
    det = np.linalg.det(triples)
    u, v, w = np.moveaxis(triples, -2, 0)
    manual = np.sum(u * np.cross(v, w), -1)
    np.testing.assert_array_equal(np.sign(det), np.sign(manual))
    a, b = np.moveaxis(np.sign(det).astype(np.int32), -1, 0)
    raw = (a * b).reshape(6, 11, 10, 3).sum((2, 3))
    pairs = (a[:, ::2] - a[:, 1::2]) * (b[:, ::2] - b[:, 1::2])
    return np.stack((raw, pairs.reshape(6, 11, 5, 3).sum((2, 3))), axis=-1)


def report(blocks):
    assert blocks.shape == (6, 11, 2)
    raw, delta = np.moveaxis(blocks, -1, 0)
    # Keep integer numerators so all ties are exact in the sign enumeration.
    diff = 5 * delta[0] - delta[1:].sum(0)
    hits = int((SIGNS @ diff >= diff.sum()).sum())
    return {
        "match_equivalent": float(165 + raw[0].sum() / 2),
        "frames": 330,
        "agreement": float(0.5 + raw[0].sum() / 660),
        "contrast": float(diff.sum() / (11 * 5 * 4 * 5 * 3)),
        "block_numerators": diff.tolist(),
        "positive_blocks": int((diff > 0).sum()),
        "tail_count": hits,
        "p": hits / 2048,
    }


def main(cache):
    check_plan()
    path = HERE / "windows.npz"
    if cache:
        sys.path.insert(0, str(HERE.parent))
        from data.census import read_stack

        cube, _ = read_stack(NAME, cache)
        windows = np.stack(
            [cube[2176:2286, 1:, i : i + 96].swapaxes(1, 2) for i in GATES]
        )
        np.savez_compressed(path, gates=windows)
    with np.load(path, allow_pickle=False) as data:
        on, off = [report(counts(x)) for x in data["gates"].astype(np.float64)]
    result = {
        "name": NAME,
        "on": on,
        "off": off,
        "predicted_direction": on["contrast"] > max(0, off["contrast"])
        and on["agreement"] > 0.5,
    }
    output = HERE / "summary.json"
    if cache:
        output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    assert result == json.loads(output.read_text(encoding="utf-8"))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="Re-extract from decoded profiles")
    main(parser.parse_args().cache)
