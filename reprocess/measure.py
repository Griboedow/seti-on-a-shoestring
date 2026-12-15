"""Run one stage of the CSI 2264 coincidence test. See protocol.md for the lock."""

import argparse
from dataclasses import dataclass

import numpy as np
import pandas as pd

from schedule import END, ROOT, SPLIT, START, query

TICKS = 100_000_000  # integer time stamps in 10^-8 day
ISOLATION = 136_000_000
GATE = 0.02
LEVELS = (0.01, 0.03, 0.05, 0.10)
HALVES = {"early": (START, SPLIT), "reserve": (SPLIT, END)}


def ticks(values):
    return np.rint(np.asarray(values) * TICKS).astype(np.int64)


def stars():
    all_stars = pd.read_csv(ROOT / "selection.csv")
    return all_stars.loc[all_stars.timing_eligible].set_index("mon").sort_index()


def fetch(half, ids, table):
    start, stop = HALVES[half]
    columns = {2: "mag_r", 3: "mag_i1,mag_i2,flag_i1,flag_i2"}[table]
    outputs = []
    for a in range(0, len(ids), 30):
        names = ",".join(f"'{name}'" for name in ids[a : a + 30])
        sql = (
            f"SELECT csimon_id,hmjd,{columns} FROM csi2264t{table} WHERE csimon_id IN ({names}) "
            f"AND hmjd >= {start} AND hmjd < {stop}"
        )
        outputs.append(query(sql))
    data = pd.concat(outputs, ignore_index=True)
    data["tick"] = ticks(data.hmjd)
    assert (data.hmjd >= start).all() and (data.hmjd < stop).all()
    return dict(tuple(data.groupby("csimon_id")))


def flux(df, column):
    mag = df[column].to_numpy(float)
    finite = np.isfinite(mag)
    f = 10 ** (-0.4 * (mag[finite] - np.median(mag[finite])))
    if not (np.isfinite(f) & (f > 0)).all():
        raise ValueError(f"Check missing value convention in {column}")
    return pd.Series(f, index=df.tick.to_numpy()[finite]).groupby(level=0).median()


def span(t, centers, left, right):
    return np.column_stack(
        (
            np.searchsorted(t, centers + round(left * TICKS)),
            np.searchsorted(t, centers + round(right * TICKS), side="right"),
        )
    )


def regions(t, centers, width):
    return np.stack(
        [
            span(t, centers, -0.68, -0.36),
            span(t, centers, -width, width),
            span(t, centers, 0.36, 0.68),
        ],
        axis=1,
    )


def medians(data, windows):
    return np.array([[np.median(data[l:r], axis=0) for l, r in w] for w in windows])


def contrast(fluxes, windows):
    m = medians(fluxes, windows)
    ref = (m[:, 0] + m[:, 2]) / 2
    return m[:, 1] / ref - 1, ref


@dataclass
class Source:
    t: np.ndarray
    ir_times: np.ndarray
    ir: np.ndarray
    windows: np.ndarray
    q: np.ndarray
    baseline: np.ndarray
    ot: np.ndarray
    opt: np.ndarray


def source(pairs, optical, ir):
    opt = flux(optical, "mag_r")
    ir1 = flux(ir[ir.flag_i1 == 1], "mag_i1")
    ir2 = flux(ir[ir.flag_i2 == 1], "mag_i2")
    times = ticks(pairs[["ir36", "ir45"]].to_numpy())
    f = np.column_stack([ir1.reindex(times[:, 0]), ir2.reindex(times[:, 1])])
    good = (
        np.isfinite(f).all(axis=1)
        & np.isin(ticks(pairs.opt36), opt.index)
        & np.isin(ticks(pairs.opt45), opt.index)
    )
    pair_t = ticks(pairs.hmjd)[good]
    centers = ticks(pairs.hmjd)[good & pairs.anchor.to_numpy()]
    windows = regions(pair_t, centers, 0.075)
    counts = windows[:, :, 1] - windows[:, :, 0]
    valid = (counts >= [2, 1, 2]).all(axis=1)
    q, ref = contrast(f[good], windows[valid])
    return Source(
        centers[valid],
        times[good],
        f[good],
        windows[valid],
        q,
        ref,
        opt.index.to_numpy(),
        opt.to_numpy(),
    )


def field(name, t, refs):
    out = []
    for other, r in refs.items():
        if other == name or not len(r.t):
            continue
        dist = np.abs(t[:, None] - r.t)
        idx = dist.argmin(axis=1)
        is_near = dist[np.arange(len(t)), idx] <= TICKS // 32  # 45 minutes
        out.append(np.where(is_near[:, None], r.q[idx], np.nan))
    out = np.stack(out)
    n = np.isfinite(out[:, :, 0]).sum(axis=0)
    valid = np.flatnonzero(n >= 5)
    return valid, n[valid], np.nanmedian(out[:, valid], axis=0)


def optical_events(src, valid):
    t = src.t[valid]
    windows = np.stack(
        (
            span(src.ot, t, -0.68, -0.36),
            span(src.ot, t, -0.28, -0.12),
            span(src.ot, t, -0.035, 0.035),
            span(src.ot, t, 0.12, 0.28),
            span(src.ot, t, 0.36, 0.68),
        ),
        axis=1,
    )
    counts = windows[:, :, 1] - windows[:, :, 0]
    ok = (counts >= [12, 6, 3, 6, 12]).all(axis=1)
    med = np.full((len(t), 5), np.nan)
    if ok.any():
        med[ok] = medians(src.opt, windows[ok])
    left, innerl, center, innerr, right = med.T
    depth = 1 - center / ((left + right) / 2)
    outer = 1 - center / np.minimum(left, right)
    inner = 1 - center / np.minimum(innerl, innerr)
    candidates = np.flatnonzero((depth >= 0.05) & (outer >= 0.03) & (inner >= 0.015))
    selected = []
    for j in sorted(candidates, key=lambda j: (-depth[j], t[j])):
        if all(abs(t[j] - t[k]) > ISOLATION for k in selected):
            selected.append(j)
    return np.array(sorted(selected), int), depth, outer, inner, counts, ok


def score(raw, ref):
    calibrated = (1 + raw) / (1 + ref) - 1
    return np.minimum(raw, calibrated).min(axis=1), calibrated


def evaluate(t, u, events):
    above = int((u[events] >= GATE).sum())
    n = len(events)
    row = {
        "n_events": n,
        "n_pass": above,
        "score": np.nan,
        "gate": False,
        "n_shifts": 0,
        "rank": np.nan,
        "rank_gate": False,
    }
    if n < 2:
        return row
    rotated = (events[None, :] + np.arange(len(t))[:, None]) % len(t)
    separated = (np.diff(np.sort(t[rotated], axis=1), axis=1) > ISOLATION).all(axis=1)
    assert separated[0]
    values = np.median(u[rotated[separated]], axis=1)
    s = values[0]
    rank = float((values >= s).mean())
    gate = bool(s >= GATE and above >= 2)
    row.update(
        score=float(s),
        gate=gate,
        n_shifts=len(values),
        rank=rank,
        rank_gate=bool(gate and len(values) >= 20 and rank <= 0.05),
    )
    return row


def add_pulses(src, positions, level):
    extra = np.zeros_like(src.ir)
    for pos in positions:
        x = (src.ir_times - src.t[pos]) / (TICKS * 0.20)
        extra += level * src.baseline[pos] * np.exp(-4 * np.log(2) * x * x)
    return src.ir + extra


def analyze_one(name, src, refs, injections=True):
    valid, counts, c = field(name, src.t, refs)
    t = src.t[valid]
    events, depth, outer, inner, ocounts, ok = optical_events(src, valid)
    raw = src.q[valid]
    u, cal = score(raw, c)
    row = {
        "mon": name,
        "n_pairs": len(src.ir),
        "n_anchor": len(src.t),
        "n_ref_ok": len(t),
        "n_opt_ok": int(ok.sum()),
        **evaluate(t, u, events),
    }
    leave_one = []
    event_rows = []
    for ei in events:
        k = valid[ei]
        keep = events[events != ei]
        leave_one.append(np.median(u[keep]) if len(keep) else np.nan)
        nn = src.windows[k, :, 1] - src.windows[k, :, 0]
        event_rows.append(
            {
                "mon": name,
                "hmjd": t[ei] / TICKS,
                "depth": depth[ei],
                "min_outer": outer[ei],
                "min_inner": inner[ei],
                "n_opt_core": ocounts[ei, 2],
                "n_ir_left": nn[0],
                "n_ir_core": nn[1],
                "n_ir_right": nn[2],
                "n_ref": counts[ei],
                "raw36": raw[ei, 0],
                "raw45": raw[ei, 1],
                "ref36": c[ei, 0],
                "ref45": c[ei, 1],
                "cal36": cal[ei, 0],
                "cal45": cal[ei, 1],
                "u": u[ei],
                "leave_one": leave_one[-1],
            }
        )
    checks = []
    if injections:
        for amp in LEVELS:
            if len(events):
                injected = add_pulses(src, valid[events], amp)
                qi, _ = contrast(injected, src.windows[valid])
                ui, _ = score(qi, c)
            else:
                ui = u
            result = evaluate(t, ui, events)
            checks.append({"mon": name, "amplitude": amp, **result})
    return row, event_rows, checks


def get_sources(half):
    tbl = stars()
    clocks = pd.read_csv(ROOT / "times.csv.gz")
    optical = fetch(half, tbl.index, 2)
    ir = fetch(half, tbl.index, 3)
    clocks = clocks[clocks.half == half].sort_values("hmjd")
    sources = {
        m: source(p, optical[m], ir[m])
        for m, p in clocks[clocks.mon.isin(tbl.index)].groupby("mon")
    }
    assert set(sources) == set(tbl.index)
    return tbl, sources


def save(table, name):
    table.to_csv(ROOT / name, index=False, lineterminator="\n", float_format="%.13g")


def main(half):
    if half == "reserve" and not (ROOT / "nomination.csv").exists():
        raise RuntimeError(
            "Run the early half and lock the nomination before opening the reserve."
        )
    tbl, sources = get_sources(half)
    refs = {m: s for m, s in sources.items() if tbl.loc[m, "lctype_corot"] == "N"}
    rows = []
    event_rows = []
    checks = []
    for m, s in sources.items():
        r, e, z = analyze_one(m, s, refs)
        rows.append(r)
        event_rows.extend(e)
        checks.extend(z)
    results = (
        pd.DataFrame(rows)
        .merge(tbl[["role", "lctype_corot"]], on="mon")
        .sort_values(["score", "mon"], ascending=[False, True])
    )
    triggers = pd.DataFrame(event_rows)
    injections = pd.DataFrame(checks)
    passed = results[(results.role == "dipper") & results.gate]
    print(
        results.groupby("role")[
            [
                "n_pairs",
                "n_anchor",
                "n_ref_ok",
                "n_opt_ok",
                "n_events",
                "n_pass",
                "gate",
                "rank_gate",
            ]
        ].sum()
    )
    print(results[results.n_events >= 2].to_string(index=False))
    save(results, half + ".csv")
    save(triggers, half + "_events.csv")
    save(injections, half + "_injections.csv")
    if half == "early":
        selected = passed.mon.iloc[0] if len(passed) else "none"
        nomination = pd.DataFrame(
            [
                {
                    "dippers": int((results.role == "dipper").sum()),
                    "pass_early": len(passed),
                    "nomination": selected,
                }
            ]
        )
        save(nomination, "nomination.csv")
        print(nomination)
    else:
        selected = pd.read_csv(ROOT / "nomination.csv").nomination.item()
        print(
            "Nominated",
            selected,
            "confirmed",
            bool(((results.mon == selected) & results.rank_gate).any()),
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("half", choices=["early", "reserve"])
    main(cli.parse_args().half)
