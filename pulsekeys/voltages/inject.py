"""Receiver-domain paired injections into all eight target blocks of the first star."""

import numpy as np
from receiver import (
    BLOCKS,
    EDGES,
    HERE,
    JONES,
    SLOTS,
    W,
    codes,
    half_sums,
    products,
    raw_manifest,
    read,
    stokes,
    summary,
    test_star,
    write,
)


def background(r, k, manifest, rng):
    # Integrate Jones cross terms on both half-slot grids exactly once.
    z = JONES[codes(r, k, manifest)[:, : EDGES[-1]]]
    carrier = rng.standard_normal((*z.shape[:2], 2)).view(np.complex128)[..., 0]
    carrier *= np.sqrt(
        (np.abs(z) ** 2).sum(2).mean(1, keepdims=True)
        / (np.abs(carrier) ** 2).mean(1, keepdims=True)
    )
    return (
        half_sums(stokes(z)),
        half_sums(np.abs(carrier) ** 2),
        half_sums(z * carrier.conj()[..., None]),
    )


def choices(rng):
    sub, phase = int(rng.integers(2)), int(rng.integers(6))
    j = rng.standard_normal((6, SLOTS + 2, 4)).view(np.complex128)
    j /= np.linalg.norm(j, axis=-1, keepdims=True)
    coded = j.copy()
    p = coded[:, 1 + phase : 1 + phase + 6 * W].reshape(6, W, 2, 3, 2)
    assert np.shares_memory(coded, p)
    signs = 2 * rng.integers(2, size=(6, W, 1)) - 1
    flip = np.sign(np.linalg.det(stokes(p))) != signs
    last = p[..., 2, :]
    last[flip] = last[flip][:, ::-1].conj() * [-1, 1]
    assert np.all(np.sign(np.linalg.det(stokes(p))) == signs)
    index = 1 + (np.arange(2 * SLOTS + 1) - sub) // 2
    return {"control": j[:, index], "code": coded[:, index]}


def components(bg, j):
    original, power, cross = bg
    a, b = cross[..., 0], cross[..., 1]
    x, y = j[..., 0], j[..., 1]
    q = 2 * (a * x.conj() - b * y.conj()).real
    m = 2 * (a * y.conj() + x * b.conj())
    return original, np.stack((q, m.real, m.imag), -1), power[..., None] * stokes(j)


def simulate(parts, ratio):
    orig, mixed, source = parts
    return products(orig + np.sqrt(ratio) * mixed + ratio * source)


def main():
    scans = read("sample.csv")
    n = len(scans) // 4
    rng = np.random.default_rng(116936)
    manifest = raw_manifest()
    bg = [background(r, k, manifest, rng) for r in scans[:2] for k in BLOCKS]
    with np.load(HERE / "counts.npz", allow_pickle=False) as archive:
        data = archive["counts"]
        off = summary(data[8:16])
        assert np.array_equal(np.stack([products(m[0]) for m in bg]), data[:8])
    ratios = (0.05, 0.10, 0.25)
    trials = []
    for run in range(24):
        grids = {(t, v): [] for t in ("control", "code") for v in ratios}
        for z in bg:
            for label, j in choices(rng).items():
                parts = components(z, j)
                for ratio in ratios:
                    grids[label, ratio].append(simulate(parts, ratio))
        for (t, v), g in grids.items():
            s = summary(np.stack(g))
            trials.append(
                dict(
                    star=scans[0]["star"],
                    run=run,
                    label=t,
                    power_ratio=v,
                    detected=int(test_star(s, off, n)),
                    **s,
                )
            )
    out = []
    for ratio in ratios:
        for label in ("control", "code"):
            a = [r for r in trials if r["label"] == label and r["power_ratio"] == ratio]
            out.append(
                {
                    "star": a[0]["star"],
                    "ratio": ratio,
                    "label": label,
                    "runs": len(a),
                    "recovered": sum(r["detected"] for r in a),
                    "mean_agreement": np.mean([r["agreement"] for r in a]),
                }
            )
    print(out)
    write("injections.csv", trials)
    write("sensitivity.csv", out)


if __name__ == "__main__":
    main()
