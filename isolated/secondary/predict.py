"""Evaluate the ZTF secondary forecasts without a phase or period search in TESS."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
GROUND = ROOT.parent / "ground"
APERTURES = ["large", "small"]


def load(r):
    f = pd.read_csv(ROOT / "flux.csv.gz")
    data = f[f.tic == r.tic]
    metadata = pd.read_csv(ROOT / "files.csv")
    metadata = metadata[metadata.tic == r.tic].set_index("sector")
    cubes = {}
    with np.load(ROOT / "pixels.npz", allow_pickle=False) as pix:
        for j, g in data.groupby("sector"):
            m = metadata.loc[j]
            a = pix[f"{r.tic}_{j}"]
            y, x = np.indices((13, 13))
            rad = np.hypot(x - m.x, y - m.y)
            assert len(a) == g.pixel.sum()
            for k, lim in zip(APERTURES, (2.0, 1.5)):
                np.testing.assert_allclose(
                    a[:, rad <= lim].astype(float).sum(axis=1),
                    g.loc[g.pixel, k],
                    atol=2e-5,
                    rtol=2e-6,
                )
            cubes[j] = (a, g[g.pixel].bjd.to_numpy(), m)
    return data, metadata, cubes


def mad(x, axis=0):
    return 1.4826 * np.median(np.abs(x - np.median(x, axis=axis)), axis=axis)


def blocks(dt, flux):
    out = []
    for j in np.unique(np.floor(dt * 24)):
        vals = flux[np.floor(dt * 24) == j]
        if len(vals) >= 3:
            out.append(vals.mean(0))
    return np.array(out)


def test(flux, error, dt, box, left, right):
    l, r, c = flux[left], flux[right], flux[box]
    f = np.minimum(np.median(l, 0), np.median(r, 0))
    loss = f - np.median(c, 0)
    sigma = np.maximum.reduce(
        [mad(l), mad(r), np.median(error[box], axis=0), np.median(error[left | right], axis=0)]
    )
    uncertainty = sigma * np.sqrt(np.pi / 2 * (1 / len(c) + 1 / min(len(l), len(r))))
    return f, loss, uncertainty


def analyze(g, epoch, period, duration, diagnose=False):
    t = g.bjd.to_numpy()
    flux = g[APERTURES].to_numpy()
    err = g[[k + "_err" for k in APERTURES]].to_numpy()
    sec = g.sector.to_numpy()
    events = []
    for cycle in range(
        int(np.ceil((t.min() - epoch) / period)), int(np.floor((t.max() - epoch) / period)) + 1
    ):
        center = epoch + cycle * period
        i, j = np.searchsorted(t, [center - 3 * duration, center + 3 * duration])
        dt = t[i:j] - center
        box = abs(dt) <= duration * 0.5
        left = dt <= -1.5 * duration
        right = dt >= 1.5 * duration
        if box.sum() < duration * 72 - 0.01 or min(left.sum(), right.sum()) < duration * 108 - 0.01:
            continue
        if not (sec[i:j] == sec[i]).all():
            continue
        f, loss, noise = test(flux[i:j], err[i:j], dt, box, left, right)
        score = loss / noise
        a = {
            "sector": sec[i],
            "cycle": cycle,
            "bjd": center,
            "n": box.sum(),
            "before": left.sum(),
            "after": right.sum(),
            "loss": loss[0],
            "small_loss": loss[1],
            "noise": noise[0],
            "small_noise": noise[1],
            "score": score[0],
            "small_score": score[1],
            "weaker": min(score),
        }
        if diagnose:
            l, r, c = [blocks(dt[k], flux[i:j][k]) for k in (left, right, box)]
            if min(map(len, [l, r, c])) >= 2:
                sig = np.maximum.reduce([mad(l), mad(r), np.median(err[i:j][box], 0) / np.sqrt(6)])
                blocked = (np.minimum(np.median(l, 0), np.median(r, 0)) - np.median(c, 0)) / sig
                a["block_score"] = min(blocked) / np.sqrt(
                    np.pi / 2 * (1 / len(c) + 1 / min(len(l), len(r)))
                )
            a.update(base=f[0], small_base=f[1])
        events.append(a)
    return events


def position(row, r, stamp):
    a, t, m = stamp
    dt = t - row["bjd"]
    w = r.duration
    reference = a[(abs(dt) >= 1.5 * w) & (abs(dt) <= 3 * w)]
    box = a[abs(dt) <= 0.5 * w]
    assert len(box) == row["n"]
    image = np.median(reference, axis=0) - np.mean(box, axis=0)
    y, x = np.indices((13, 13))
    rad = np.hypot(x - m.x, y - m.y)
    weights = np.where(rad <= 2.4, np.maximum(image, 0), 0)
    cx = np.sum(weights * x) / weights.sum()
    cy = np.sum(weights * y) / weights.sum()
    row.update(
        dx=cx - m.x,
        dy=cy - m.y,
        distance=np.hypot(cx - m.x, cy - m.y),
        other=np.hypot(cx - m.other_x, cy - m.other_y),
    )
    return image


def profile(g, r, events):
    rows = []
    for e in events:
        q = g[abs(g.bjd - e["bjd"]) <= r.duration]
        for x in q.itertuples():
            rows.append(
                {
                    "tic": r.tic,
                    "sector": e["sector"],
                    "cycle": e["cycle"],
                    "dt": (x.bjd - e["bjd"]) * 24,
                    "bin": round((x.bjd - e["bjd"]) * 144),
                    "loss": e["base"] - x.large,
                    "small": e["small_base"] - x.small,
                }
            )
    d = pd.DataFrame(rows)
    p = d.groupby("bin").loss.median()
    use = p[p >= p.max() * 0.5]
    return d, np.average(use.index / 6, weights=use), p.max()


def combined(events):
    if not events:
        return np.nan
    return sum(a["weaker"] for a in events) / np.sqrt(len(events))


def run():
    forecasts = pd.read_csv(GROUND / "secondary.csv")
    eventlog = []
    tests = []
    profiles = []
    controls = []
    images = {}
    for r in forecasts.itertuples():
        g, m, cubes = load(r)
        p0 = pd.read_csv(GROUND / f"forecast_{r.tic}.csv").iloc[0]
        anchor = r.epoch - 2457000
        pred = analyze(g, anchor, r.period, r.duration, True)
        profile_data, dt, peak = profile(g, r, pred)
        profiles.append(profile_data)
        for e in pred:
            images[f"{r.tic}_{e['cycle']}"] = position(e, r, cubes[e["sector"]])
            eventlog.append(dict(tic=r.tic, kind="secondary", **e))
        for kind, offset in [("primary", 0), ("half", 0.5)]:
            for e in analyze(g, p0.epoch - 2457000 + offset * r.period, r.period, r.duration, True):
                eventlog.append(dict(tic=r.tic, kind=kind, **e))
        observed = combined(pred)
        null = []
        mag = {256299188: 13.533, 229944268: 15.316}[r.tic]
        rate = 10 ** (0.4 * (20.44 - mag)) * ({256299188: 0.17, 229944268: 0.085}[r.tic])
        # Each translation keeps the same period and width. Inject only in-box.
        for shift in range(1000):
            events = analyze(g, anchor + r.period * shift / 1000, r.period, r.duration)
            if len(events) < 2:
                continue
            stat = combined(events)
            null.append(stat)
            row = {"tic": r.tic, "shift": shift, "n": len(events), "score": stat}
            for k, frac in [("base", 0), ("quarter", 0.25), ("full", 1.0)]:
                hits = 0
                for a in events:
                    h = m.loc[a["sector"]]
                    y, x = np.indices((13, 13))
                    rad = np.hypot(x - h.x, y - h.y)
                    kern = np.exp(-0.5 * (rad / 0.9) ** 2)
                    frac1, frac2 = [kern[rad <= radius].sum() / kern.sum() for radius in (2, 1.5)]
                    hits += int(
                        min(
                            a["score"] + frac * rate * frac1 / a["noise"],
                            a["small_score"] + frac * rate * frac2 / a["small_noise"],
                        )
                        >= 5
                    )
                row[k] = hits
            controls.append(row)
        np.testing.assert_allclose(observed, null[0])
        rank = np.mean(np.array(null) >= observed - 1e-8)
        hits = sum(e["weaker"] >= 5 for e in pred)
        distance = np.hypot(np.mean([e["dx"] for e in pred]), np.mean([e["dy"] for e in pred]))
        passed = hits >= 2 and abs(dt) <= 24 * r.tolerance and rank < 0.01 and len(null) >= 500
        tests.append(
            {
                "tic": r.tic,
                "measured": len(pred),
                "supported": hits,
                "score": observed,
                "translations": len(null),
                "upper": rank,
                "centroid_hours": dt,
                "limit_hours": r.tolerance * 24,
                "peak": peak,
                "expected_rate": rate,
                "detector_mean": distance,
                "timing_passed": passed,
            }
        )
        print(tests[-1], flush=True)
    for name, d in [
        ("events", pd.DataFrame(eventlog)),
        ("controls", pd.DataFrame(controls)),
        ("profiles", pd.concat(profiles)),
    ]:
        d.to_csv(ROOT / (name + ".csv"), index=False, float_format="%.14g")
    np.savez_compressed(ROOT / "difference.npz", **images)
    from stack import stack

    positions = stack(False)
    summary = pd.DataFrame(tests).merge(positions[["tic", "target_distance"]], on="tic")
    summary["passed"] = summary.timing_passed & (summary.target_distance < 1)
    summary.to_csv(ROOT / "summary.csv", index=False, float_format="%.14g")


if __name__ == "__main__":
    run()
