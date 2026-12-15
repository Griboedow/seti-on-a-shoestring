"""Common waveforms and fixed four-arm contrasts at Kepler-27's exposure numbers."""

import warnings

import numpy as np
import pandas as pd

from panels import GROUPS, MINIMUM, TAGS, load
from select_field import SCR
from series import FIELDS, SIGNS, record, save, target_quarter

warnings.filterwarnings(
    "ignore", message="All-NaN slice encountered", category=RuntimeWarning
)


def center(x, n):
    count = np.isfinite(x).sum(axis=0)
    median = np.nanmedian(x, axis=0)
    median[count < n] = np.nan
    plus = np.divide(
        (x > 0).sum(axis=0), count, out=np.full(len(count), np.nan), where=count >= n
    )
    return median, count, plus


def huber(field, target, guard):
    ok = np.isfinite(field + target) & ~guard
    n = int(ok.sum())
    if n < 300:
        return np.nan, np.nan, n
    X = np.column_stack([np.ones(n), field[ok]])
    y = target[ok]
    w = np.ones(n)
    for _ in range(25):
        b = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
        w = np.sqrt(1.5 / np.maximum(np.abs(y - X @ b), 1.5))
    return *b, n


def bootstrap(vals, w, nstar, rng):
    # Whole stars resampled jointly in time. Shared detector noise remains common.
    use = np.any(w > 0, axis=0)
    samples = vals[:, use]
    if np.min(np.isfinite(samples).sum(axis=0)) < nstar:
        return {}
    ix = rng.integers(len(vals), size=(1000, len(vals)))
    med = np.nanmedian(samples[ix], axis=1)
    mat = med @ w[:, use].T
    return {
        f"{arm}_{key}": x
        for arm, v in [("direct", mat[:, 0]), ("contrast", mat @ SIGNS)]
        for key, x in zip(["lo", "hi"], np.nanquantile(v, [0.025, 0.975]))
    }


def analyze(quarters):
    rng = np.random.default_rng(20261215027)
    estimates, individual, cadences, gains, boot, profile = [], [], [], [], [], []
    for q in quarters:
        for group, nstar in MINIMUM.items():
            if group not in ["near_relay", "far_relay"] and q.q not in (10, 15):
                continue
            panel = load(group, q.q)
            for tag in TAGS:
                if tag == "native" and group not in GROUPS:
                    continue
                for field in FIELDS:
                    if group not in GROUPS and field == "background":
                        continue
                    data = panel[f"{tag}_{field}_z"]
                    med, count, plus = center(data, nstar)
                    pp, _, _ = center(panel[f"{tag}_{field}_ppm"], nstar)
                    target = q.target[field]["z"]
                    intercept, slope, n = huber(med, target, q.guard)
                    key = {"group": group, "mask": tag, "field": field, "quarter": q.q}
                    gains.append(
                        dict(
                            **key,
                            n_stars=len(data),
                            n_outside=n,
                            offset=intercept,
                            gain=slope,
                        )
                    )
                    # The intercept cancels exactly within a complete contrast.
                    preds = {
                        "target": target,
                        "median": med,
                        "unit": target - med,
                        "trained": target - intercept - slope * med,
                        "star_ppm": q.target[field]["ppm"],
                        "median_ppm": pp,
                    }
                    if tag == "matched" and group in GROUPS:
                        np.savez_compressed(
                            SCR / f"wave_{group}_{q.q}_{field}.npz", **preds
                        )
                        for i in np.flatnonzero(q.active):
                            cadences.append(
                                dict(
                                    **key,
                                    cadenceno=q.cad[i],
                                    n=count[i],
                                    positive=plus[i],
                                    **{k: v[i] for k, v in preds.items()},
                                )
                            )
                        if group == "local":
                            ep = 3 if q.q == 10 else 10
                            win = np.flatnonzero(q.weights[ep][0] > 0)
                            for i in range(win.min() - 50, win.max() + 51):
                                profile.append(
                                    dict(
                                        **key,
                                        cadenceno=q.cad[i],
                                        episode=ep,
                                        weight=q.weights[ep][0, i],
                                        n=count[i],
                                        positive=plus[i],
                                        valid=q.raw["valid"][i],
                                        target_mask=q.raw["occult"][i],
                                        **{k: v[i] for k, v in preds.items()},
                                    )
                                )
                    for ep, w in q.weights.items():
                        k = {**key, "episode": ep}
                        for label, f in preds.items():
                            estimates.append(dict(**k, source=label, **record(w, f)))
                        if tag == "matched" and group in GROUPS:
                            boot.append(dict(**k, **bootstrap(data, w, nstar, rng)))
                        if (
                            group in GROUPS
                            and field != "background"
                            and tag == "matched"
                        ):
                            for kic, row in zip(panel["kic"], data):
                                individual.append(
                                    dict(**k, kic=int(kic), **record(w, row, 0.80))
                                )
            print("computed", q.q, group, flush=True)
    for tab, name in [
        (estimates, "arms"),
        (individual, "individual"),
        (cadences, "cadences"),
        (gains, "gains"),
        (boot, "bootstrap"),
        (profile, "profiles"),
    ]:
        save(pd.DataFrame(tab), name + ".csv")
    return pd.DataFrame(estimates), pd.DataFrame(individual)


def summary(a, h):

    cols = ["direct", "contrast"]
    combined = []
    for field in FIELDS:
        for (group, tag), d in a[a.field.eq(field)].groupby(["group", "mask"]):
            for name, ids in [
                ("leaders", [3, 10]),
                ("others_Q10_Q15", [2, 9]),
                ("four", [2, 3, 9, 10]),
                ("all11", list(range(1, 12))),
            ]:
                g = d[d.episode.isin(ids)]
                if g.episode.nunique() != len(ids):
                    continue
                est = g.groupby("source")[cols].sum(min_count=len(ids))
                record = {"group": group, "mask": tag, "field": field, "sample": name}
                for col in cols:
                    for m in ["target", "median", "unit", "trained"]:
                        record[f"{m}_{col}"] = est.loc[m, col]
                    record[f"removed_{col}"] = (
                        1 - est.loc["trained", col] / est.loc["target", col]
                    )
                combined.append(record)
    table = pd.DataFrame(combined)
    save(table, "totals.csv")
    ranks = []
    for (group, field), d in h.groupby(["group", "field"]):
        target = a[
            (a.group == group)
            & (a.field == field)
            & (a["mask"] == "matched")
            & (a.source == "target")
        ]
        cases = [(str(ep), [ep]) for ep in sorted(target.episode.unique())]
        cases += [
            ("leaders", [3, 10]),
            ("Q10_Q15", [2, 3, 9, 10]),
            ("all11", list(range(1, 12))),
        ]
        for label, episodes in cases:
            if not set(episodes).issubset(target.episode):
                continue
            u = d[d.episode.isin(episodes) & (d.coverage >= 0.8 - 1.0e-9)]
            truth = target[target.episode.isin(episodes)][cols].sum()
            for strict in [True, False]:
                v = u[u.complete] if strict else u
                values = v.groupby("kic")[cols].sum(min_count=len(episodes))
                for col in cols:
                    y = values[col].dropna()
                    ranks.append(
                        {
                            "group": group,
                            "field": field,
                            "case": label,
                            "exact": strict,
                            "quantity": col,
                            "target": truth[col],
                            "n": len(y),
                            "greater_equal": (y >= truth[col]).sum(),
                            "median": y.median(),
                            "q10": y.quantile(0.1),
                            "q90": y.quantile(0.9),
                            "maximum": y.max(),
                        }
                    )
    save(pd.DataFrame(ranks), "ranks.csv")
    print(
        table[
            (table["mask"] == "matched")
            & (table.field != "background")
            & table.group.isin(GROUPS)
            & table["sample"].isin(["leaders", "all11"])
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    q = [target_quarter(i) for i in range(9, 17)]
    summary(*analyze(q))
