"""Offline cross-checks of the archived grids, statistics, receiver and signal model."""

import gzip
import json
import re

import numpy as np
from fetch import BLOCK
from inject import choices, components
from receiver import (
    BLOCKS,
    CHANNEL,
    EDGES,
    FS,
    HEAD,
    HERE,
    JONES,
    SLOTS,
    L,
    W,
    analyze,
    grid_p,
    half_sums,
    products,
    read,
    stokes,
)
from select_files import select


def compare_csv(name, computed):
    recorded = read(name)
    assert len(recorded) == len(computed)
    for r, c in zip(recorded, computed):
        assert r.keys() == c.keys()
        for key, z in c.items():
            if isinstance(z, (str, bool)):
                assert str(z) == r[key]
            else:
                np.testing.assert_allclose(z, float(r[key]), rtol=0, atol=1.0e-12)


def check_inputs():
    scans = read("sample.csv")
    intervals = read("ranges.csv")
    selected, info = select(gzip.decompress((HERE / "index.json.gz").read_bytes()))
    assert info == json.loads((HERE / "selection.json").read_text())
    compare_csv("sample.csv", selected)
    assert len({r["id"] for r in scans}) == 104
    assert len({r["star"] for r in scans}) == 26
    assert len(intervals) == 416
    assert {(r["id"], int(r["block"])) for r in intervals} == {
        (r["id"], k) for r in scans for k in BLOCKS
    }
    for r in intervals:
        k = int(r["block"])
        assert int(r["first"]) == k * (HEAD + BLOCK)
        assert int(r["last"]) - int(r["first"]) + 1 == HEAD + 6 * CHANNEL
        assert int(r["packet"]) == 16144 * k
        assert re.fullmatch(r"[a-f0-9]{64}", r["sha256"])
    assert np.isclose(L / FS, 128.0e-6, rtol=1.0e-13)
    for label in ("code", "control"):
        for level in (0.05, 0.10, 0.25):
            rows = [
                r
                for r in read("injections.csv")
                if r["label"] == label and float(r["power_ratio"]) == level
            ]
            (report,) = [
                r
                for r in read("sensitivity.csv")
                if r["label"] == label and float(r["ratio"]) == level
            ]
            assert len(rows) == int(report["runs"]) == 24
            assert sum(int(r["detected"]) for r in rows) == int(report["recovered"])
            assert (
                abs(
                    float(report["mean_agreement"])
                    - np.mean([float(r["agreement"]) for r in rows])
                )
                < 1.0e-12
            )


def check_math():
    # Independent bit-by-bit construction following the GBT CUDA decoder.
    for byte in range(256):
        vals = [
            (3.335875, 1.0, -1.0, -3.335875)[
                ((byte >> b) & 1) + 2 * ((byte >> (b + 1)) & 1)
            ]
            for b in (0, 2, 4, 6)
        ]
        assert JONES[byte].tolist() == [complex(*vals[:2]), complex(*vals[2:])]
    # A direct determinant implementation with different indexing must match all grids.
    rng = np.random.default_rng(42)
    half = rng.normal(size=(6, 2 * SLOTS + 1, 3))
    fast = products(half)
    for sub in (0, 1):
        for phase in range(6):
            slots = (
                half[:, sub + 2 * phase : sub + 2 * phase + 12 * W]
                .reshape(2, 3, W, 2, 3, 2, 3)
                .sum(5)
            )
            signs = np.sign(np.linalg.det(slots))
            test = fast[sub, phase]
            assert (test[:, 1] == 3 * W).all()
            assert np.array_equal(
                test[:, 0], (signs[..., 0] == signs[..., 1]).sum((1, 2))
            )
            assert np.array_equal(test[:, 2:], (signs > 0).sum((1, 2)))
    transform = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    for sign in (-1, 1):
        assert np.array_equal(
            fast[..., :2], products(half @ (sign * transform))[..., :2]
        )
    a = rng.random((8, 6))
    direct = a[0]
    for row in a[1:]:
        direct = np.add.outer(direct, row)
    assert grid_p(a) == np.mean(direct >= a[:, 0].sum() - 1.0e-12)
    # Check the injection cross terms against sample-level voltage addition.
    codes = rng.integers(256, size=(1, EDGES[-1]))
    z = JONES[codes]
    carrier = rng.normal(size=(1, EDGES[-1], 2)).view(np.complex128)[..., 0]
    state = choices(rng)["code"][:1]
    bg = (
        half_sums(stokes(z)),
        half_sums(abs(carrier) ** 2),
        half_sums(z * carrier.conj()[..., None]),
    )
    orig, mixed, source = components(bg, state)
    wave = carrier[..., None] * np.repeat(state, np.diff(EDGES), axis=1)
    np.testing.assert_allclose(
        half_sums(stokes(z + 0.5 * wave)),
        orig + 0.5 * mixed + 0.25 * source,
        atol=1.0e-9,
        rtol=1.0e-10,
    )


if __name__ == "__main__":
    check_inputs()
    check_math()
    blocks, group, out = analyze()
    compare_csv("stars.csv", group)
    compare_csv("blocks.csv", blocks)
    expected = json.loads((HERE / "results.json").read_text())
    assert out.keys() == expected.keys()
    for k, v in out.items():
        np.testing.assert_allclose(v, expected[k], atol=1.0e-12, rtol=0)
    print(
        "Verified 416 block references, paired and per-star tests, sensitivity summaries and receiver algebra."
    )
