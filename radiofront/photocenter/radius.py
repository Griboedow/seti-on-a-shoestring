"""Ask whether an unresolved, highly polarized source is displaced from its host."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import binom

from reduce import HERE


def match(df):
    df = df[~df.star.isin(["SRSC 00015", "SRSC 01282"])].copy()
    df = df[
        (df.radius >= 0) & (df.bmin > 0) & np.isfinite(df.radius) & np.isfinite(df.bmin)
    ].copy()
    df["obs"] = pd.to_datetime(df.obs, format="mixed")
    df["error"] = np.maximum(0.1, np.hypot(df.era, df.edec))
    df["default"] = (df.era == 2) & (df.edec == 2)
    pairs = []
    for _, g in df.groupby(["star", "frequency"]):
        for a, b in combinations(g.itertuples(index=False), 2):
            if (
                a.obs.date() == b.obs.date()
                or a.block == b.block
                or a.default != b.default
            ):
                continue
            if max(a.I, b.I) > 2 * min(a.I, b.I):
                continue
            if max(a.error, b.error) > 1.5 * min(a.error, b.error):
                continue
            low, high = sorted([a, b], key=lambda t: abs(t.high))
            if high.limit or (not low.limit and low.V * high.V <= 0):
                continue
            gap = abs(high.high) - abs(low.high)
            if gap < 0.1:
                continue
            pairs.append((-gap, abs(high.obs - low.obs), a.row, b.row, low, high))
    kept = []
    used = set()
    stars = set()
    for *_, low, high in sorted(pairs):
        if low.star in stars or low.block in used or high.block in used:
            continue
        used.update((low.block, high.block))
        stars.add(low.star)
        kept.extend((low, high))
    print(len(pairs), "eligible pairs;", len(stars), "stars on disjoint blocks")
    return pd.DataFrame(kept)


def paired(g, key):
    return g[key].to_numpy().reshape(-1, 2)


def score(radii, noise, half, valid=True):
    raw = (radii[..., 1] > radii[..., 0]) & valid
    std = radii / noise
    adjusted = (std[..., 1] > std[..., 0]) & valid
    n = radii.shape[-2]
    p = binom.sf(raw.sum(axis=-1) - 1, n, 0.5)
    q = binom.sf(adjusted.sum(axis=-1) - 1, n, 0.5)
    passed = (p <= 0.01) & (q <= 0.01)
    for mask in [half, ~half]:
        for signs in (raw, adjusted):
            passed &= 2 * signs[..., mask].sum(axis=-1) > mask.sum()
    return raw, adjusted, p, q, passed


def sensitivity(g, radii, noise, half):
    rng = np.random.default_rng(247317)
    n = len(half)
    trials = 2048
    angle = rng.uniform(-np.pi, np.pi, (trials, n, 2))
    peak = np.abs(paired(g, "high"))
    limit = paired(g, "limit")
    ratio = np.where(limit, peak * rng.random(angle.shape), peak)
    swap = rng.random((trials, n, 1)) < 0.5
    control = np.where(swap, ratio[:, :, ::-1], ratio)
    parallax = paired(g, "parallax")[:, 0]
    assert np.min(parallax) > 0
    beam = paired(g, "bmin").min(axis=1)
    rows = []
    for model, scales in [
        ("arcsec", [0, 0.5, 1, 2, 4]),
        ("au", [10, 30, 50]),
        ("swap", [2]),
    ]:
        for scale in scales:
            separation = scale * (parallax / 1000 if model == "au" else np.ones(n))
            shift = separation[None, :, None] * (control if model == "swap" else ratio)
            r = np.hypot(radii * np.cos(angle) + shift, radii * np.sin(angle))
            valid = (r.max(axis=-1) <= 6) & (separation <= beam / 2)
            raw, adj, _, _, ok = score(r, noise, half, valid)
            full = score(r, noise, half)[-1]
            rows.append(
                {
                    "model": model,
                    "separation": scale,
                    "trials": trials,
                    "median_larger": np.median(raw.sum(axis=-1)),
                    "median_adjusted": np.median(adj.sum(axis=-1)),
                    "unresolved": np.sum(separation <= beam / 2),
                    "mean_included": valid.mean(),
                    "pass": ok.sum(),
                    "uncensored": full.sum(),
                }
            )
    return pd.DataFrame(rows)


def run():
    g = match(pd.read_csv(HERE / "visits.csv.gz"))
    half = paired(g, "ra0")[:, 0] >= 180
    noise = np.sqrt(paired(g, "era") ** 2 + paired(g, "edec") ** 2 + 0.25)
    radii = paired(g, "radius")
    raw, adj, p, q, ok = score(radii, noise, half)
    print("raw and adjusted", p, q, "pass", ok)
    print(
        "median radii",
        np.median(radii, axis=0),
        "median individual change",
        np.median(radii[:, 1] - radii[:, 0]),
    )
    print(
        "distance pc", np.percentile(1000 / paired(g, "parallax")[:, 0], [0, 50, 100])
    )
    print(
        "radii range",
        radii.min(),
        radii.max(),
        "minor beam",
        np.percentile(g.bmin, [0, 50, 100]),
    )
    groups = {"all": np.ones_like(half), "first": ~half, "second": half}
    for key in ("obs", "I", "error"):
        values = paired(g, key)
        groups[key + "_higher"] = values[:, 1] > values[:, 0]
        groups[key + "_lower"] = values[:, 1] < values[:, 0]
        groups[key + "_equal"] = values[:, 1] == values[:, 0]
    counts = pd.DataFrame(
        [
            {
                "case": name,
                "N": mask.sum(),
                "larger": raw[mask].sum(),
                "adjusted": adj[mask].sum(),
            }
            for name, mask in groups.items()
        ]
    )
    injections = sensitivity(g, radii, noise, half)
    g["role"] = np.tile(["low", "high"], len(half))
    for filename, data in [("pairs", g), ("results", counts), ("recovery", injections)]:
        data.to_csv(HERE / (filename + ".csv"), index=False, float_format="%.12g")
    print(counts.to_string(index=False))
    print(injections.to_string(index=False))


if __name__ == "__main__":
    run()
