"""Stokes handedness of paired triples. See protocol.md for the fixed test."""

import hashlib
import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from fetch import BLOCKS, CHANNEL, FS, HEAD, HERE, header, location, read, write

LEVELS = np.array([3.335875, 1.0, -1.0, -3.335875])
FEEDS = LEVELS[(np.arange(256)[:, None] >> np.array([0, 2, 4, 6])) & 3]
JONES = FEEDS[:, ::2] + 1j * FEEDS[:, 1::2]
L = 375
H = 187
W = ((CHANNEL - H) // L - 5) // 6
SLOTS = 6 * W + 5
# Each adjacent pair of half-slot sums gives one slot on one of the two grids.
EDGES = np.ravel(np.arange(SLOTS + 1)[:, None] * L + np.array([0, H]))
assert EDGES[-1] <= CHANNEL and L / FS == 0.000128


def stokes(x):
    a, b = x[..., 0], x[..., 1]
    c = 2 * a * b.conj()
    return np.stack((np.abs(a) ** 2 - np.abs(b) ** 2, c.real, c.imag), axis=-1)


def half_sums(x):
    return np.add.reduceat(x[:, : EDGES[-1]], EDGES[:-1], axis=1)


def products(q):
    """[subslot, phase, acquisition/evaluation, matches/valid/first positive/second positive]."""
    vals = q[:, :-1] + q[:, 1:]
    v = vals.reshape(6, SLOTS, 2, 3).transpose(2, 0, 1, 3)
    a, b, c = v[:, :, :-2], v[:, :, 1:-1], v[:, :, 2:]
    det = np.einsum("...i,...i->...", a, np.cross(b, c))
    # Treat roundoff-scale scalar triple products as degenerate.
    mag = (
        np.linalg.norm(a, axis=-1)
        * np.linalg.norm(b, axis=-1)
        * np.linalg.norm(c, axis=-1)
    )
    sign = np.where(abs(det) <= 128 * np.finfo(float).eps * mag, 0, np.sign(det))
    r = sign[:, :, :-3].reshape(2, 2, 3, W, 6)
    s = sign[:, :, 3:].reshape(2, 2, 3, W, 6)
    ok = (r * s) != 0
    return np.stack(
        [m.sum((2, 3)) for m in ((r * s) > 0, ok, (r > 0) & ok, (s > 0) & ok)], -1
    ).transpose(0, 2, 1, 3)


def codes(r, k, declared):
    b = location(r["id"], k).read_bytes()
    assert hashlib.sha256(b).hexdigest() == declared[(r["id"], k)]
    header(r, k, b)
    return np.frombuffer(b, dtype=np.uint8, offset=HEAD).reshape(6, CHANNEL)


def raw_manifest():
    return {(r["id"], int(r["block"])): r["sha256"] for r in read("ranges.csv")}


def reduce():
    declared = raw_manifest()
    table = stokes(JONES)

    def one(task):
        r, k = task
        x = codes(r, k, declared)
        return products(half_sums(table[x]))

    jobs = [(r, k) for r in read("sample.csv") for k in BLOCKS]
    with ThreadPoolExecutor(3) as pool:
        grids = []
        for i, rec in enumerate(pool.map(one, jobs), 1):
            grids.append(rec)
            if i % 50 == 0:
                print("Reduced", i, "of", len(jobs), flush=True)
    data = np.asarray(grids, dtype=np.uint16)
    assert data.shape == (len(jobs), 2, 6, 2, 4)
    name = HERE / "counts.npz"
    if name.exists():
        with np.load(name, allow_pickle=False) as archive:
            np.testing.assert_array_equal(data, archive["counts"])
    else:
        np.savez_compressed(
            name,
            counts=data,
            ids=np.array([[int(r["id"]), k] for r, k in jobs], dtype=int),
        )


def rate_grid(counts):
    assert np.all(counts[..., 1] > 0)
    prop = counts[..., 0] / counts[..., 1]
    n = len(counts)
    winner = prop[..., 0].reshape(n, 12).argmax(axis=1)
    index = np.arange(n)
    sub, phase = winner // 6, winner % 6
    check = counts[index, sub, :, 1, :]
    rates = check[..., 0] / check[..., 1]
    rotation = (np.arange(6)[None, :] + phase[:, None]) % 6
    aligned = rates[index[:, None], rotation]
    selected = check[index, phase]
    return aligned, selected, sub, phase


def grid_p(a):
    assert a.shape == (8, 6)

    # Exact upper tail over 6^8 choices. Split into two halves to avoid a long enumeration.
    def sums(x):
        return np.add.outer(np.add.outer(x[0], x[1]), np.add.outer(x[2], x[3])).ravel()

    left = sums(a[:4])
    right = np.sort(sums(a[4:]))
    count = (len(right) - np.searchsorted(right, a[:, 0].sum() - left - 1.0e-12)).sum()
    return float(count / 6**8)


def summary(counts):
    a, checked, _sub, _phase = rate_grid(counts)
    excess = a[:, 0] - a[:, 1:].mean(1)
    h = checked.sum(0)
    return {
        "p": grid_p(a),
        "agreement": a[:, 0].mean(),
        "other": a[:, 1:].mean(),
        "excess": excess.mean(),
        "visit1": excess[:4].mean(),
        "visit2": excess[4:].mean(),
        "words": int(h[1]),
        "matches": int(h[0]),
        "positive_a": h[2] / h[1],
        "positive_b": h[3] / h[1],
    }


def test_star(on, off, n):
    return bool(
        on["p"] <= 0.00625 / n
        and on["agreement"] > 0.5
        and on["visit1"] > 0
        and on["visit2"] > 0
        and on["excess"] > off["excess"]
        and off["p"] > 0.00625
    )


def analyze():
    scans = read("sample.csv")
    stars = sorted({r["star"] for r in scans})
    with np.load(HERE / "counts.npz", allow_pickle=False) as arc:
        data = arc["counts"]
        assert arc["ids"].tolist() == [[int(r["id"]), k] for r in scans for k in BLOCKS]
    assert data.shape == (16 * len(stars), 2, 6, 2, 4)
    assert np.all(data[..., 1] <= 3 * W)
    blocks = []
    a, checked, sub, phase = rate_grid(data)
    for i, (r, k) in enumerate((r, k) for r in scans for k in BLOCKS):
        blocks.append(
            {
                "star": r["star"],
                "direction": r["direction"],
                "visit": r["visit"],
                "id": r["id"],
                "block": k,
                "subslot": int(sub[i]),
                "phase": int(phase[i]),
                "matches": int(checked[i, 0]),
                "valid": int(checked[i, 1]),
                "agreement": a[i, 0],
                "reference_other": a[i, 1:].mean(),
            }
        )
    group = []
    for i, star in enumerate(stars):
        assert [
            (r["star"], r["direction"], r["visit"]) for r in scans[4 * i : 4 * i + 4]
        ] == [(star, s, v) for s in ("ON", "OFF") for v in ("1", "2")]
        on, off = (
            summary(data[16 * i : 16 * i + 8]),
            summary(data[16 * i + 8 : 16 * i + 16]),
        )
        group.append(
            dict(
                star=star,
                **{"on_" + k: v for k, v in on.items()},
                **{"off_" + k: v for k, v in off.items()},
                bonferroni_p=min(1.0, on["p"] * len(stars)),
                pass_individual=test_star(on, off, len(stars)),
            )
        )
    delta = np.array([r["on_excess"] - r["off_excess"] for r in group])
    rng = np.random.default_rng(20261215)
    signs = 2 * rng.integers(2, size=(99999, len(stars)), dtype=np.int8) - 1
    tail = (
        1 + np.count_nonzero((signs * delta).sum(1) >= delta.sum() - 1.0e-12)
    ) / 100000.0
    out = {
        "stars": len(stars),
        "on_scans": len(scans) // 2,
        "off_scans": len(scans) // 2,
        "bytes": len(data) * (HEAD + 6 * CHANNEL),
        "seconds_per_star_per_direction": 8 * CHANNEL / FS,
        "on_seconds": len(data) * CHANNEL / FS / 2,
        "ws_per_block_per_channel": W,
        "on_valid_words": sum(r["on_words"] for r in group),
        "off_valid_words": sum(r["off_words"] for r in group),
        "individuals_passing": sum(r["pass_individual"] for r in group),
        "individual_threshold": 0.00625 / len(stars),
        "paired_excess": delta.mean(),
        "paired_p": tail,
    }
    for k in (
        "on_agreement",
        "on_excess",
        "on_other",
        "off_agreement",
        "off_excess",
        "off_other",
    ):
        out[k] = float(np.mean([r[k] for r in group]))
    out["population_pass"] = bool(tail <= 0.00625 and out["on_excess"] > 0)
    return blocks, group, out


def main():
    blocks, group, out = analyze()
    write("blocks.csv", blocks)
    write("stars.csv", group)
    (HERE / "results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)
    print("Largest individual score", min(group, key=lambda x: x["on_p"]))


if __name__ == "__main__":
    import sys

    if "--reduce" in sys.argv:
        reduce()
    main()
