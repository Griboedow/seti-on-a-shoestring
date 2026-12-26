"""Recompute three fixed pulse tests from the archived NumPy arrays."""

import csv
from pathlib import Path

import numpy as np
from scipy.special import bdtrc

HERE = Path(__file__).resolve().parent
CHAOS = HERE.parent / "chaos"
KEYS = HERE.parent / "pulsekeys"
LEVEL = 0.05 / 3


def table(file, rows):
    with (HERE / file).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: format(v, ".10g") if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def signs(x):
    assert np.isfinite(x).all()
    n, k = np.count_nonzero(x), np.count_nonzero(x > 0)
    # P(X >= k) for X binomial(n, 1/2), conditioned on the number of non-ties.
    return n, k, bdtrc(k - 1, n, 0.5) if k else 1.0


def orientation(y):
    return -1 if np.mean(y) < 0 else 1


def wings(gates):
    raw = gates[:4096].astype(float)
    assert raw.shape == (4096, 385, 2)
    left = raw[:, 128:192].sum(axis=1)
    right = raw[:, 192:256].sum(axis=1)
    baseline = raw[:, :64].sum(axis=1) + raw[:, -64:].sum(axis=1)
    return left - right, left + right - baseline


def parity(series):
    return (series[::2] - series[1::2]).reshape(-1, 16, 2).mean(axis=1)


def profile():
    with np.load(CHAOS / "parkes_count/gates.npz") as archive:
        d, s = wings(archive["on"])
        control = parity(wings(archive["control"])[0])[32:]
    scale = d[:1024].std(axis=0)
    offset = (-1.0) ** np.arange(len(d))[:, None] * scale
    rows = []
    for label, rate in [
        ("sky", 0),
        ("balanced", 0.1),
        ("balanced", 0.5),
        ("left_only", 0.5),
    ]:
        for sign in (1, -1) if rate else (0,):
            change = sign * rate * offset
            signal = parity(d + change)
            direction = orientation(signal[:32])
            total = parity(s + change if label == "left_only" else s)[32:]
            for channel, values in enumerate((direction * signal[32:]).T):
                n, k, p = signs(values)
                median_d = np.median(values)
                a, b = np.median(values.reshape(2, -1), axis=1)
                median_s = np.median(total[:, channel])
                blank = np.median(control[:, channel])
                passed = (
                    p <= LEVEL
                    and min(a, b) > 0
                    and max(abs(median_s), abs(blank)) < 0.2 * abs(median_d)
                )
                rows.append(
                    {
                        "test": label,
                        "offset_sd": sign * rate,
                        "channel": channel,
                        "direction": direction,
                        "units": n,
                        "positive": k,
                        "p": p,
                        "median_D": median_d,
                        "first_D": a,
                        "second_D": b,
                        "median_S": median_s,
                        "blank_D": blank,
                        "stream_pass": int(passed),
                    }
                )
    table("profile.csv", rows)
    print("Profile stream passes", [r["stream_pass"] for r in rows])


def words(y):
    """Scores by [quarter, offset, unit, 4-spin displacement, word index]."""
    qlen = 8 * (len(y) // 32)
    count = (qlen - 7) // 24
    assert count > 0
    q = y[: 4 * qlen].reshape(4, qlen)
    delta = np.sign(np.diff(q, axis=1))
    score = -(delta[:, :-6] * delta[:, 6:] + delta[:, 2:-4] * delta[:, 4:-2]) / 2
    indices = (
        np.arange(8)[:, None, None, None]
        + 24 * np.arange(count)[:, None, None]
        + np.array([[0, 8], [4, 12]])
    )
    return score[:, indices]


def mirror(x, control, sources):
    score = words(x).mean(axis=-1)
    diff = score[..., 0] - score[..., 1]
    phase = diff[0].mean(axis=-1).argmax()
    later = diff[1:, phase]
    quarters = later.mean(axis=1)
    n, k, p = signs(later)
    raw = score[1:, phase, :, 0].mean()
    blank = control[1:, phase, :, 0].mean() - control[1:, phase, :, 1].mean()
    passed = (
        p <= LEVEL / sources
        and min(quarters) > 0
        and raw >= 0.2
        and later.mean() > blank
    )
    return {
        "phase": phase,
        "units": later.size,
        "nonzero": n,
        "positive": k,
        "p": p,
        "adjusted": min(p * sources, 1.0),
        "raw": raw,
        "advantage": later.mean(),
        "q2": quarters[0],
        "q3": quarters[1],
        "q4": quarters[2],
        "blank": blank,
        "passed": int(passed),
    }


def mirror_search():
    data = {}
    for folder in ("response", "deep/response", "reference/data", "intervals/data"):
        with np.load(KEYS / folder / "windows.npz") as archive:
            for name in archive.files:
                assert name not in data
                data[name] = archive[name]
    rows, trials = [], []
    rng = np.random.default_rng(7941)
    for idx, (name, original) in enumerate(sorted(data.items())):
        assert np.isfinite(original).all()
        pulse, base, early, late = original.T
        x = pulse - base
        blank = words(early - late).mean(axis=-1)
        result = mirror(x, blank, len(data))
        rows.append(dict(source=name, rotations=len(x), **result))
        if idx >= 48:
            continue
        scale = np.std(x[: 8 * (len(x) // 32)])
        offset = int(rng.integers(8))
        # Start one word before the selected phase so both ends are populated.
        signs4 = rng.choice([-1.0, 1.0], size=(4, len(x) // 8 + 2))
        a, b, c, d = signs4

        pattern = (a, b, -b, -a)
        fixed = tuple(np.full_like(arr, arr[0]) for arr in pattern)
        for label, strength, pairs in (
            ("mirror", 0.5, pattern),
            ("mirror", 2, pattern),
            ("unrelated", 2, (a, b, c, d)),
            ("periodic", 2, fixed),
        ):
            seq = np.stack(pairs, axis=1).ravel()
            seq = np.stack([seq, -seq], axis=1).ravel()
            start = 8 - offset
            y = x + strength * scale * seq[start : start + len(x)]
            r = mirror(y, blank, len(data))
            trials.append(
                {
                    "source": name,
                    "model": label,
                    "strength": strength,
                    "actual": offset,
                    "fitted": r["phase"],
                    "passed": r["passed"],
                    "exact": int(r["phase"] == offset),
                }
            )

    table("mirror.csv", rows)
    table("injections.csv", trials)
    print(
        "Mirror",
        len(rows),
        sum(r["rotations"] for r in rows),
        sum(r["passed"] for r in rows),
        min(rows, key=lambda r: r["p"]),
    )
    for label, strength in sorted({(r["model"], r["strength"]) for r in trials}):
        group = [r for r in trials if r["model"] == label and r["strength"] == strength]
        print(
            label,
            strength,
            "passes, correct offsets, both",
            *(sum(r[key] for r in group) for key in ("passed", "exact")),
            sum(r["passed"] * r["exact"] for r in group),
        )


def vela_inputs():
    parts = []
    for study in ("pulsar_swing", "pulsar_dilution"):
        with np.load(CHAOS / study / "profiles.npz") as archive:
            parts.append(
                {
                    k: archive[k]
                    for k in ("rotation", "x", "off", "endpoints", "channels")
                }
            )
    rotations = np.concatenate([p["rotation"] for p in parts])
    order = np.argsort(rotations)[-116:]
    np.testing.assert_array_equal(rotations[order], np.arange(48, 164))
    x, off, ends, channels = (
        np.concatenate([p[k] for p in parts])[order]
        for k in ("x", "off", "endpoints", "channels")
    )
    x, off = x.astype(complex), off.astype(complex)
    n = channels.sum(axis=-1)
    assert n.min() >= 20 and not (channels[:, 0] & channels[:, 1]).any()
    sigma = np.sqrt(np.mean(abs(off) ** 2, axis=-1, keepdims=True) / 2)
    good = ((abs(x) >= 5 * sigma) & (ends <= 0.01 * 4 * n[..., None])).all(axis=1)
    triples = good[:, :-2] & good[:, 1:-1] & good[:, 2:]
    return x, off, triples


def edges(x):
    return np.angle(x[:, :, 1:] * x[:, :, :-1].conj())


def jumps(angle, mask):
    product = np.prod(np.sin(angle), axis=1)
    contrast = product[:, :-1] - product[:, 1:]
    contrast[:, 1::2] *= -1
    return (contrast * mask).sum(axis=1) / mask.sum(axis=1).clip(min=1)


def polarization():
    x, off, mask = vela_inputs()
    observed = edges(x)
    blank = jumps(edges(off), mask)
    good = mask.sum(axis=1) >= 5
    spin = np.arange(48, 164)
    train = good & (spin < 80)
    first = good & (spin >= 80) & (spin < 112)
    second = good & (spin >= 112)
    late = first | second
    assert train.any() and first.any() and second.any()
    rows = []

    def test(model, trial, degrees, angle):
        signal = jumps(angle, mask)
        direction = orientation(signal[train])
        n, k, p = signs(direction * signal[late])
        a, b, pooled = [direction * signal[i].mean() for i in (first, second, late)]
        control = direction * blank[late].mean()
        passed = (
            min(first.sum(), second.sum()) >= 10
            and min(a, b) > 0
            and pooled > control
            and p <= LEVEL
        )
        rows.append(
            {
                "model": model,
                "trial": trial,
                "degrees": degrees,
                "direction": direction,
                "training": train.sum(),
                "group_a": first.sum(),
                "group_b": second.sum(),
                "triples": mask[late].sum(),
                "units": n,
                "positive": k,
                "p": p,
                "a": a,
                "b": b,
                "pooled": pooled,
                "blank": control,
                "passed": int(passed),
            }
        )

    test("sky", 0, 0, observed)
    print("Vela", rows[0])
    rng = np.random.default_rng(7942)
    for trial in range(24):
        bits = rng.choice([-1.0, 1.0], size=(len(x), 2, x.shape[-1] // 2))
        for model, degrees, pattern in (
            ("paired", 5, bits[:, :1]),
            ("paired", 20, bits[:, :1]),
            ("unrelated", 20, bits),
            ("alternating", 20, np.ones_like(bits[:, :1])),
        ):
            steps = np.repeat(pattern, 2, axis=-1)
            steps[..., 1::2] *= -1
            angle = observed + np.deg2rad(2 * degrees) * np.diff(steps, axis=-1)
            test(model, trial, degrees, angle)
    table("vela.csv", rows)
    for model, deg in sorted({(r["model"], r["degrees"]) for r in rows}):
        print(
            model,
            deg,
            sum(
                r["passed"] for r in rows if r["model"] == model and r["degrees"] == deg
            ),
        )


if __name__ == "__main__":
    profile()
    mirror_search()
    polarization()
