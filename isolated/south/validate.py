"""Measure fixed clocks and negative controls in the reserved southern sectors."""

import sys

import numpy as np
import pandas as pd
from astropy.time import Time
from fit import evaluate, events, setup
from phot import ROOT, clean, reduce_sector


def test_clocks(g):
    d = setup(g)
    clocks = pd.read_csv(ROOT / "locked.csv")
    old = pd.read_csv(ROOT.parent / "repeat" / "locked.csv")
    old = old[(old.tic == 375033106) & (old.sign == 1)]
    controls = pd.concat([clocks, old], ignore_index=True)
    t, _z, _cad = d
    checks = []
    rows = []
    for r in controls.itertuples():
        p, e, w = r.period, r.epoch, r.width
        observed, boxes = evaluate(d, p, e, w, r.sign)
        shifts = e + p * np.arange(2000) / 2000
        cycle = np.arange(np.floor((t[0] - e) / p) - 1, np.ceil((t[-1] - e) / p) + 1)
        mid = shifts[:, None] + cycle[None, :] * p
        total, count = events(*d, mid.ravel(), w, r.sign)
        width = len(cycle)
        total = total.reshape(len(shifts), width, 2)
        count = count.reshape(len(shifts), width)
        sums = count.sum(1)
        valid = (count > 0).sum(1) >= 2
        scores = total.sum(1).min(1) / np.sqrt(np.maximum(1, sums))
        np.testing.assert_allclose(scores[0], observed["stat"])
        upper = np.mean(scores[valid] >= observed["stat"] - 1e-8) if valid[0] else np.nan
        hit = (
            observed["supported"] >= 2
            and observed["stat"] >= 5
            and valid.sum() >= 500
            and upper < 0.01
        )
        checks.append(dict(**observed, tested=valid.sum(), upper=upper, timing_pass=hit))
        for row in boxes[boxes.n > 0].itertuples():
            q = g[abs(g.bjd - row.time) <= w / 2]
            assert len(q) == row.n
            rows.append(
                {
                    "period": p,
                    "sign": r.sign,
                    "bjd": row.time,
                    "sector": int(q.sector.iloc[0]),
                    "n": len(q),
                    "score": row.score,
                    "sky": q.background_z.sum() / np.sqrt(len(q)),
                    "rate": q.large_loss.mean(),
                    "date": Time(row.time + 2457000, format="jd", scale="tdb").iso,
                }
            )
    a = pd.DataFrame(checks)
    b = pd.DataFrame(rows)
    a.to_csv(ROOT / "validation.csv", index=False, float_format="%.14g")
    b.to_csv(ROOT / "events.csv", index=False, float_format="%.14g")
    print(a.round(6).to_string(index=False))
    print(b[b.period == a.period.iloc[0]].round(4).to_string(index=False))
    return a.iloc[0], b[b.period == a.period.iloc[0]]


def localize(g, signal, b, refresh):
    counts = pd.read_csv(ROOT.parent / "sky" / "scores.csv")
    pred = counts.loc[counts.source_id.eq(5480059965377428096), "rate"].iloc[0]
    geometry = pd.read_csv(ROOT / "test_files.csv").set_index("sector")
    archive = {}
    if not refresh:
        with np.load(ROOT / "pixels.npz", allow_pickle=False) as data:
            archive = dict(data)
    records = []
    controls = []
    for row in b.itertuples():
        r = next(k for k in pd.read_csv(ROOT / "all.csv").itertuples() if k.sector == row.sector)
        m = geometry.loc[r.sector]
        v, u = np.indices((13, 13))
        radius = np.hypot(u - m.x, v - m.y)
        kernel = np.exp(-0.5 * (radius / 0.9) ** 2)
        kernel /= kernel.sum()
        expected = pred * kernel[radius <= 2].sum()
        w = signal.width
        a = g[g.sector == r.sector]
        inside = abs(a.bjd - row.bjd) <= w / 2
        out = (abs(a.bjd - row.bjd) >= 1.5 * w) & (abs(a.bjd - row.bjd) <= 3 * w)
        j = inside | out
        key = f"sector{r.sector}"
        if refresh:
            z, _, res = reduce_sector(r, retain=True)
            loc = pd.Index(z["index"]).get_indexer(a.loc[j, "index"])
            assert min(loc) >= 0
            archive[key] = res[loc].astype("f4")
        stamp = archive[key].astype(float)
        assert len(stamp) == j.sum()
        raw = stamp[:, radius <= 2].sum(1)
        np.testing.assert_allclose(raw, a.loc[j, "large"], atol=2.0e-5, rtol=2e-6)
        drop = np.mean(stamp[out[j]], axis=0) - np.mean(stamp[inside[j]], axis=0)
        weights = np.where(radius <= 2.4, np.maximum(drop, 0), 0)
        cx = (weights * u).sum() / weights.sum()
        cy = (weights * v).sum() / weights.sum()
        records.append(
            {
                "sector": r.sector,
                "rate": drop[radius <= 2].sum(),
                "expected": expected,
                "samples": inside.sum(),
                "reference": out.sum(),
                "x": cx,
                "y": cy,
                "target_distance": np.hypot(cx - m.x, cy - m.y),
                "neighbor_distance": np.hypot(cx - m.other_x, cy - m.other_y),
            }
        )
        for delta in np.arange(-25, 26):
            if delta == 0:
                continue
            q = a[abs(a.bjd - row.bjd - delta) <= w / 2]
            if len(q) * 200 < w * 86400 * 0.5:
                continue
            level = []
            fake = []
            for k, rad in [("large", 2), ("small", 1.5)]:
                valid = q[k + "_z"].abs() > 1.0e-7
                sig = np.median(q.loc[valid, k + "_loss"] / q.loc[valid, k + "_z"])
                score = q[k + "_z"].sum() / np.sqrt(len(q))
                level.append(score)
                fake.append(score + pred * kernel[radius <= rad].sum() * np.sqrt(len(q)) / sig)
            controls.append(
                {
                    "sector": r.sector,
                    "days": delta,
                    "n": len(q),
                    "score": min(level),
                    "injected": min(fake),
                }
            )
    if refresh:
        np.savez_compressed(ROOT / "pixels.npz", **archive)
    x = pd.DataFrame(records)
    y = pd.DataFrame(controls)
    x.to_csv(ROOT / "localization.csv", index=False, float_format="%.12g")
    y.to_csv(ROOT / "injection.csv", index=False, float_format="%.12g")
    print(x.round(3).to_string(index=False))
    print(
        "Shifted boxes",
        len(y),
        "full loss above 3",
        sum(y.injected >= 3),
        "unmodified",
        sum(y.score >= 3),
    )


if __name__ == "__main__":
    data = clean(pd.read_csv(ROOT / "test.csv.gz"))
    signal, b = test_clocks(data)
    localize(data, signal, b, "--extract" in sys.argv)
