"""Retrospective checks of timing from the drawn voltages alone."""
import json

import numpy as np

from traces import HERE, load, edges
from joint import confusion

T = (np.arange(1750) + .5) * .0004
FREQ = np.arange(5500, 12501) / 100


def centers(v):
    c = np.percentile(v, [10, 90])
    last = None
    for _ in range(100):
        new = v >= c.mean()
        if not new.any() or new.all():
            raise ValueError("Both levels required")
        if np.array_equal(new, last):
            return c
        c = np.array([v[~new].mean(), v[new].mean()])
        last = new
    raise RuntimeError("Two-means failed")


def received(v):
    filt = np.column_stack([np.convolve(z, np.ones(5) / 5, "same") for z in v.T])
    c = np.array([centers(z[2:698]) for z in filt.T])
    hard = filt >= c.mean(axis=1)
    trans = [T[1:][q[1:] != q[:-1]] - .0002 for q in hard.T]
    train = [t[(t >= T[2]) & (t <= T[697])] for t in trans]
    return c, hard, train, trans


def fit(times, grid=FREQ):
    if not len(times):
        raise ValueError("No edges")
    z = np.exp(2j * np.pi * grid[:, None] * times).mean(axis=1)
    i = np.flatnonzero(abs(z) >= abs(z).max() - 1e-10)[0]
    return float(grid[i]), float(np.angle(z[i]) / (2 * np.pi) % 1), float(abs(z[i]))


def readings(f, phase, y, hard):
    mid = (np.arange(-1, int(f) + 1) + phase + .5) / f
    mid = mid[(mid >= T[712]) & (mid <= T[1747])]
    ix = np.floor(mid / .0004).astype(int)
    return confusion(y[ix], hard[ix].astype(float))["joint"]


def judge(conf):
    tab = np.asarray(conf)
    bal = []
    for bit in (2, 1):
        above = (np.arange(4) & bit) > 0
        correct = [tab[q][:, q].sum() / tab[q].sum() if tab[q].sum() else 0
                   for q in [above, ~above]]
        bal.append(float(np.mean(correct)))
    return float(np.trace(tab) / max(tab.sum(), 1)), bal


def predict(clock, y, hard, actual, compare=False):
    f, p, coherence = clock
    late = [t[(t >= .284) & (t < .7)] for t in actual]
    delta = [np.abs((t * f - p + .5) % 1 - .5) for t in late]
    near = [int(np.sum(q <= 1 / 6)) for q in delta]
    matrix = readings(f, p, y, hard)
    agreement, recall = judge(matrix)
    ok = all(len(q) >= 8 and n >= .8 * len(q) for q, n in zip(delta, near))
    score = dict(hz=f, phase_cycles=p, concentration=coherence, n=[len(q) for q in late],
                 near=near, joint=matrix, agreement=agreement, recall=recall,
                 timing=ok, pass_all=ok and agreement >= .95 and min(recall) >= .8)
    if compare:
        acc = np.array([judge(readings(f, (p + k/64) % 1, y, hard))[0] for k in range(64)])
        score["phases_better"] = int((acc > agreement).sum())
        score["phases_equal"] = int((acc == agreement).sum())
    return score


def match(a, b):
    a, b = [v[(v >= T[717]) & (v <= T[1742])] for v in (a, b)]
    i = j = n = 0
    while i < len(a) and j < len(b):
        err = a[i] - b[j]
        if abs(err) <= .002 + 1e-14:
            n += 1
            i += 1
            j += 1
        elif err < 0:
            i += 1
        else:
            j += 1
    return dict(true=len(a), drawn=len(b), matched=n)


def asynchronous(y, hard):
    window = np.lib.stride_tricks.sliding_window_view(hard, 11, axis=0)
    mask = np.all(window[712:1738] == hard[717:1743, :, None], axis=2)
    a, b = y[717:1743], hard[717:1743].astype(float)
    out = {}
    for key, keep in [("all", np.ones(len(a), bool)), ("blue", mask[:, 0]),
                      ("red", mask[:, 1]), ("both", mask.all(axis=1))]:
        matrix = confusion(a[keep], b[keep])["joint"]
        fraction, recall = judge(matrix)
        out[key] = dict(joint=matrix, n=int(keep.sum()), agreement=fraction, recall=recall)
    counts, used = [np.array(out[k]["joint"]).sum(1) for k in ["all", "both"]]
    out["coverage"] = (used / np.maximum(counts, 1)).tolist()
    out["pass_all"] = (out["both"]["agreement"] >= .98 and min(out["coverage"]) >= .6 and
                       min(out[k]["recall"][i] for i, k in enumerate(["blue", "red"])) >= .95)
    return out


def controls():
    g = np.random.default_rng(55125)
    items = {}
    for regular in (True, False):
        rows = []
        for trial in range(64):
            start = g.uniform(0, .0125)
            y = np.zeros((len(T), 2), int)
            true = []
            for j in range(2):
                t = np.r_[start, start + np.cumsum(
                    np.full(120, .0125) if regular else g.uniform(.007, .018, 120))]
                b = g.integers(0, 2, len(t) + 1)
                true.append(t[np.diff(b) != 0])
                y[:, j] = b[np.searchsorted(t, T)]
            _, hard, train, _ = received(y + g.normal(0, .12, y.shape))
            rows.append(predict(fit(np.concatenate(train)), y, hard, true))
        items["regular" if regular else "irregular"] = dict(
            timing=sum(r["timing"] for r in rows), full=sum(r["pass_all"] for r in rows),
            within_one_hz=sum(abs(r["hz"] - 80) <= 1 for r in rows))
    return items


def audit(data):
    v = np.array([np.interp(T + 2.44, *data[k].T) for k in ("blue", "red")]).T
    c, hard, train, trans = received(v)
    # The clock and thresholds above do not see the black paths.
    joint = np.concatenate(train)
    clock = fit(joint)
    cmd = [data[k] for k in ("ma", "mb")]
    actual = [edges(z) - 2.44 for z in cmd]
    y = np.column_stack([(np.searchsorted(a, T) + int(z[0, 1] == z[:, 1].max())) % 2
                         for a, z in zip(actual, cmd)])
    early = np.concatenate([t[(t >= T[2]) & (t <= T[697])] for t in actual])
    out = dict(levels=c.tolist(), fit_edges=list(map(len, train)),
               edges=[match(a, b) for a, b in zip(actual, trans)], smooth=asynchronous(y, hard),
               raw=asynchronous(y, v >= c.mean(axis=1)))
    for key, key_clock in [
        ("pooled", clock), ("nominal", fit(joint, np.array([80]))),
        ("blue", fit(train[0])), ("red", fit(train[1])), ("commands", fit(early)),
    ]:
        out[key] = predict(key_clock, y, hard, actual, True)
    return out


if __name__ == "__main__":
    d = audit(load())
    d["controls"] = controls()
    (HERE / "timing.json").write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")
    for k, s in d.items():
        if isinstance(s, dict) and "hz" in s:
            print(k, s["hz"], s["concentration"], s["near"], s["n"], s["agreement"], s["recall"])
        elif k in ("smooth", "raw"):
            print(k, s["coverage"], s["both"], s["pass_all"])
        else:
            print(k, s)
