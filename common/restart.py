"""Empirical recovery profiles and whole-episode sensitivity to spacecraft gaps."""

import numpy as np
import pandas as pd

from select_field import SCR
from series import FIELDS, record, save, target_quarter

LONG = [(0, 12), (12, 24), (24, 49), (49, 98)]
SHORT = [(0, 3), (3, 6), (6, 12)]
SCHEMES = ["raw", "far_trained", "local_trained", "combined_trained"]


def flags(q):
    d = q.times
    windows = {}
    for kind in ["quarter", "long"]:
        for low, high in LONG:
            mask = (d["kind"] == kind) & (d["age"] >= low) & (d["age"] < high)
            windows[kind, low, high] = (mask, d["start"])
    for low, high in SHORT:
        windows["desat", low, high] = (
            (d["short"] >= low) & (d["short"] < high),
            q.cad - d["short"],
        )
    return windows


def data(q, field, mode):
    if mode == "raw":
        return q.target[field]["z"]
    group = (
        "local"
        if mode == "local_trained" or (mode == "combined_trained" and q.q in [10, 15])
        else "far_relay"
    )
    with np.load(SCR / f"wave_{group}_{q.q}_{field}.npz") as f:
        return f["trained"]


def correct(qs, field, mode):
    # Exclude every coefficient cadence and its entire running-median neighborhood.
    cube = {q.q: data(q, field, mode) for q in qs}
    stamp = {q.q: flags(q) for q in qs}
    any_recovery = {
        q.q: np.any(np.stack([v[0] for v in stamp[q.q].values()]), axis=0) for q in qs
    }
    background = np.concatenate([cube[q.q][~q.guard & ~any_recovery[q.q]] for q in qs])
    level = np.nanmedian(background)
    delta = {q.q: np.zeros(len(q.cad)) for q in qs}
    unknown = {q.q: np.zeros(len(q.cad), bool) for q in qs}
    stats = []
    for bin_id in stamp[qs[0].q]:
        kind, low, high = bin_id
        train = []
        start = []
        for q in qs:
            selected, since = stamp[q.q][bin_id]
            # Estimate the long-recovery profile outside short desaturations
            # and then estimate the remaining desaturation profile.
            ok = selected & ~q.guard & np.isfinite(cube[q.q])
            if kind != "desat":
                ok &= ~((q.times["short"] >= 0) & (q.times["short"] < 12))
            train.extend((cube[q.q] - delta[q.q])[ok])
            start.extend(since[ok])
        enough = len(train) >= 10 and len(set(start)) >= 3
        shift = np.median(train) - level if enough else np.nan
        test = 0
        for q in qs:
            selected = stamp[q.q][bin_id][0]
            test += int(np.sum(selected & q.active))
            if enough:
                delta[q.q][selected] += shift
            else:
                unknown[q.q] |= selected
        stats.append(
            {
                "mode": mode,
                "field": field,
                "kind": kind,
                "lo": low,
                "hi": high,
                "n": len(train),
                "n_starts": len(set(start)),
                "baseline": level,
                "shift": shift,
                "n_test": test,
            }
        )
    out = []
    for q in qs:
        mask = any_recovery[q.q]
        long = np.any(
            np.array([v[0] for k, v in stamp[q.q].items() if k[0] != "desat"]), axis=0
        )
        short = np.any(
            np.array([v[0] for k, v in stamp[q.q].items() if k[0] == "desat"]), axis=0
        )
        for ep, w in q.weights.items():
            idx = np.any(w > 0, axis=0)
            raw = record(w, cube[q.q])
            adj = record(w, cube[q.q] - delta[q.q])
            out.append(
                {
                    "mode": mode,
                    "field": field,
                    "episode": ep,
                    "quarter": q.q,
                    "any_restart": bool((idx & mask).any()),
                    "direct_restart": bool(((w[0] > 0) & mask).any()),
                    "any_long": bool((idx & long).any()),
                    "any_short": bool((idx & short).any()),
                    "unknown": int((idx & unknown[q.q]).sum()),
                    "n_exposure": int(idx.sum()),
                    "before": raw["contrast"],
                    "after": adj["contrast"],
                    "direct_before": raw["direct"],
                    "direct_after": adj["direct"],
                }
            )
    return stats, out


def main():
    qs = [target_quarter(i) for i in range(9, 17)]
    records = []
    result = []
    for field in FIELDS:
        for mode in SCHEMES:
            sample = (
                [q for q in qs if q.q in [10, 15]] if mode == "local_trained" else qs
            )
            a, b = correct(sample, field, mode)
            records.extend(a)
            result.extend(b)
    save(pd.DataFrame(records), "restart_profiles.csv")
    df = pd.DataFrame(result)
    save(df, "restart_episodes.csv")
    summary = []
    for (mode, field), u in df.groupby(["mode", "field"]):
        sets = {
            "covered": np.ones(len(u), bool),
            "leaders": u.episode.isin([3, 10]),
            "drop_direct": ~u.direct_restart,
            "drop_any": ~u.any_restart,
            "drop_long": ~u.any_long,
            "drop_short": ~u.any_short,
        }
        for key, take in sets.items():
            g = u[take]
            summary.append(
                dict(
                    mode=mode,
                    field=field,
                    sample=key,
                    n=len(g),
                    unknown=g.unknown.sum(),
                    **{
                        name: g[name].sum(min_count=max(1, len(g)))
                        for name in ["before", "after", "direct_before", "direct_after"]
                    },
                )
            )
    s = pd.DataFrame(summary)
    save(s, "restart_totals.csv")
    print(
        s[
            (s.field != "background")
            & s["sample"].isin(["covered", "leaders", "drop_any"])
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
