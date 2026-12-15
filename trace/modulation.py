"""Diagnostic of shared subscan modulation in cataloged narrow lines and MLc1."""

import argparse
from itertools import product

import numpy as np
import pandas as pd

from local import FIRST, interpolate, spectra
from matched import frequency
from original import original_on
from predict import DT, MID, NATIVE, REL_TIME, ROOT, SIGMA, STEP, block, hits
from retrieve import BLOCKS, raw, verify_freeze

TEMPO = ROOT / "modulation_tracks.csv"


def pairs(x, y, dt):
    # Require reciprocal nearest neighbors under a constant-acceleration proxy.
    f = x.mid.to_numpy()[:, None]
    g = y.mid.to_numpy()[None, :]
    u = x.drift.to_numpy()[:, None]
    v = y.drift.to_numpy()[None, :]
    residual = g - f - 0.5 * dt * (v + u)
    score = (residual / 20.0) ** 2 + ((u - v) / 0.06) ** 2
    score[(abs(residual) > 50) | (abs(v - u) > 0.15)] = np.inf
    ij = np.argmin(score, axis=1)
    ji = np.argmin(score, axis=0)
    return {i: j for i, j in enumerate(ij) if ji[j] == i and np.isfinite(score[i, j])}


def select():
    catalog = hits()[::2]
    records = []
    for b in sorted(BLOCKS + [248]):
        seq = [
            t[
                (t.snr >= 20)
                & (t.mid > frequency(b, 0) + 500)
                & (t.mid < frequency(b, NATIVE - 1) - 500)
            ].reset_index(drop=True)
            for t in catalog
        ]
        if min(map(len, seq)) == 0:
            continue
        a = pairs(seq[0], seq[1], MID[1] - MID[0])
        c = pairs(seq[1], seq[2], MID[2] - MID[1])
        for i, j in a.items():
            if j not in c:
                continue
            choice = [t.iloc[k] for t, k in zip(seq, [i, j, c[j]])]
            record = {"block": b, "moving": max(abs(r.drift) for r in choice) > 0.04}
            for k, r in enumerate(choice):
                assert block(r.mid) == b
                record.update(
                    {
                        f"row{k + 1}": int(r.row),
                        f"f{k + 1}": r.mid,
                        f"v{k + 1}": r.drift,
                        f"snr{k + 1}": r.snr,
                    }
                )
            records.append(record)
    df = pd.DataFrame(records).sort_values(["block", "row1"])
    df.to_csv(TEMPO, index=False, float_format="%.10f")
    print("Tracks", len(df), "moving", df.moving.sum())


def response(power, position, width, split=False):
    """Estimate signed peak response with symmetric side references."""
    radius = int(np.ceil(10 * np.max(width))) + 1
    k = np.rint(position).astype(int)[:, None] + np.arange(-radius, radius + 1)
    assert k.min() >= 0 and k.max() < power.shape[-1]
    measured = np.take_along_axis(power, k, axis=1)
    dx = (k - position[:, None]) / width[:, None]
    core = np.exp(-0.5 * dx**2)
    ref = np.exp(-0.5 * (dx + 6) ** 2) + np.exp(-0.5 * (dx - 6) ** 2)

    def value(keep):
        s, t = keep * core, keep * ref
        w = s - t * (s.sum(axis=1) / t.sum(axis=1))[:, None]
        return (w * measured).sum(axis=1) / (w * core).sum(axis=1)

    if split:
        return np.stack([value(1.0), value(k % 2 == 0), value(k % 2 != 0)])
    return value(1.0)


def target():
    data = spectra()
    series = []
    for j in range(3):
        g = data[j * 2].astype(float)
        f, v = interpolate(j * 2, "line")
        widths = np.hypot(SIGMA[j], v * DT / np.sqrt(12)) / STEP
        h = response(
            g / np.median(g, axis=1, keepdims=True),
            (f - FIRST) / STEP,
            widths,
            split=True,
        )
        series.append(h)
    return np.stack(series)


def z(x, detrend):
    a = x - x.mean(axis=-1, keepdims=True)
    if detrend:
        a -= ((a @ REL_TIME) / (REL_TIME @ REL_TIME))[..., None] * REL_TIME
    return a / np.maximum(np.linalg.norm(a, axis=-1, keepdims=True), 1.0e-20)


def cyclic(target, ref, detrend):
    # One common circular shift in each visit preserves correlations among controls.
    a = z(target, detrend)
    b = z(ref, detrend)
    corr = np.stack([b @ np.roll(a, k, axis=-1)[..., None] for k in range(16)], axis=1)[
        ..., 0
    ]
    values = np.asarray(list(product(range(16), repeat=3)))
    null = (corr[0, values[:, 0]] + corr[1, values[:, 1]] + corr[2, values[:, 2]]) / 3
    return corr[:, 0], null


def reliability():
    g = target()
    rows = []
    for d in (False, True):
        by, perm = cyclic(g[:, 1], g[:, 2:3], d)
        score = by.mean()
        rows.append(
            {
                "detrended": d,
                "r1": by[0, 0],
                "r2": by[1, 0],
                "r3": by[2, 0],
                "r_mean": score,
                "p_shift": np.mean(perm[:, 0] >= perm[0, 0]),
            }
        )
    x = pd.DataFrame(rows)
    print(x.round(3).to_string(index=False))
    x.to_csv(ROOT / "modulation_split.csv", index=False, float_format="%.8f")


def measure():
    verify_freeze()
    df = pd.read_csv(TEMPO)
    _, old = original_on()
    observations = np.zeros((3, len(df), 16))
    for b, subset in df.groupby("block"):
        for j in (1, 2, 3):
            p = old[2 * (j - 1)] if b == 248 else raw(b, j)[1]
            med = np.median(p, axis=1, keepdims=True)
            data = p / med
            for i, line in subset.iterrows():
                v = line[f"v{j}"]
                pos = (line[f"f{j}"] - frequency(b, 0) + v * REL_TIME) / STEP
                width = np.full(16, np.hypot(5.0, v * DT / np.sqrt(12)) / STEP)
                observations[j - 1, i] = response(data, pos, width)
    power = target()[:, 0]
    out = []
    summary = []
    for d in (False, True):
        by, perm = cyclic(power, np.arcsinh(observations / 0.05), d)
        mean = by.mean(axis=0)
        extreme = np.max(abs(perm), axis=1)
        p_global = np.mean(extreme[:, None] >= abs(perm[0])[None, :], axis=0)
        p_each = np.mean(abs(perm) >= abs(perm[0])[None, :], axis=0)
        choice = np.argmax(abs(by[:2].mean(axis=0)))
        result = pd.DataFrame(
            {
                "row1": df.row1,
                "detrended": d,
                "moving": df.moving,
                "r1": by[0],
                "r2": by[1],
                "r3": by[2],
                "r_mean": mean,
                "p_shift": p_each,
                "p_global": p_global,
                "top_from_two": np.arange(len(df)) == choice,
            }
        )
        out.append(result)
        for group, mask in [
            ("all", np.ones(len(df), dtype=bool)),
            ("moving", df.moving.to_numpy()),
            ("slow", ~df.moving.to_numpy()),
        ]:
            sub = np.max(abs(perm[:, mask]), axis=1)
            summary.append(
                {
                    "detrended": d,
                    "group": group,
                    "n": mask.sum(),
                    "max_abs_r": sub[0],
                    "q95": np.quantile(sub, 0.95),
                    "p_shift": np.mean(sub >= sub[0]),
                    "r3_selected": by[2, choice] if group == "all" else np.nan,
                }
            )
    pd.concat(out).to_csv(
        ROOT / "modulation_correlations.csv", index=False, float_format="%.8f"
    )
    pd.DataFrame(summary).to_csv(
        ROOT / "modulation_summary.csv", index=False, float_format="%.8f"
    )
    print(pd.DataFrame(summary).round(3).to_string(index=False))
    print(pd.concat(out).query("top_from_two").round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["select", "test"])
    if parser.parse_args().stage == "select":
        select()
        reliability()
    else:
        measure()
