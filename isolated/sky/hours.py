"""Exploratory 10 to 20 hour flanks for four sustained Gaia losses."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from cutouts import product
from measure import X, Y, contrast, fit, residual

ROOT = Path(__file__).resolve().parent
JAN = ROOT.parent / "january"
KEYS = ["t", "x", "y", "quality", "flux", "err", "index"]


def subset():
    rows = []
    for w in [ROOT, JAN]:
        r = pd.read_csv(w / "ranked.csv")
        d = r.merge(pd.read_csv(w / "detector.csv"), on=["source_id", "transit_id"])
        q = pd.read_csv(w / "scores.csv")
        rows.append(
            d[d.floor > 0][
                [
                    "source_id",
                    "transit_id",
                    "sector",
                    "ccd",
                    "camera",
                    "ra_now",
                    "dec_now",
                    "tdb",
                    "g_loss",
                    "floor",
                ]
            ].merge(q[q["shift"] == 0][["source_id", "rate"]], on="source_id")
        )
    d = pd.concat(rows, ignore_index=True)
    assert d.source_id.tolist() == [
        5481831003731432704,
        2251955536316460160,
        5480059965377428096,
        2258964167029150208,
    ]
    return d


def save():
    archive = {}
    for i, r in enumerate(subset().itertuples()):
        w = JAN if r.sector == 20 else ROOT
        a = product(r, w, None, True)
        keep = np.zeros(len(a["t"]), bool)
        for shift in range(-24, 25, 2):
            lag = abs(a["t"] - r.tdb - shift) * 24
            keep |= (lag <= 20) & ((lag >= 10) | (lag <= 1) | (shift == 0))
        for k in ["quality", "flux", "err", "t"]:
            archive[f"{i}_{k}"] = a[k][keep]
        for k in ["x", "y"]:
            archive[f"{i}_{k}"] = np.asarray(a[k])
        archive[f"{i}_index"] = np.flatnonzero(keep)
    np.savez_compressed(ROOT / "hours.npz", **archive)


def analyze(m, r, shift):
    x, y = X - m["x"], Y - m["y"]
    radius = np.hypot(x, y)
    dt = (m["t"] - r.tdb - shift) * 24
    center = np.argmin(abs(dt))
    if abs(dt[center]) > 0.25:
        return {"status": "no frame"}, []
    if m["quality"][center] != 0:
        return {"status": "quality"}, []
    chosen = np.flatnonzero((abs(dt) <= 20) & (m["quality"] == 0))
    data = {}
    for j in chosen:
        f, e = m["flux"][j].astype(float), m["err"][j].astype(float)
        valid = np.isfinite(f + e) & (e > 0)
        if not valid[radius <= 3].all():
            continue
        f[~valid] = np.nan
        data[j] = (f, e, valid)
    if center not in data:
        return {"status": "bad pixels"}, []
    sides = ([j for j in data if dt[j] <= -10], [j for j in data if dt[j] >= 10])
    info = {"before": len(sides[0]), "after": len(sides[1]), "index": m["index"][center]}
    if min(map(len, sides)) < 8:
        return dict(status="short baseline", **info), []
    both = sides[0] + sides[1]
    ref = np.median([data[j][0] for j in both], axis=0)
    gy, gx = np.gradient(ref)
    design = np.stack([np.ones_like(x), x, y, ref - np.nanmedian(ref), gx, gy], axis=-1)
    good = np.isfinite(design).all(axis=2) & data[center][2]
    bg = good & (radius > 3) & (radius < 9.5)
    assert bg.sum() >= 100 and good[radius <= 2].all()
    # Reserve key 6 for the tested frame, as in the original 13-frame code.
    renamed = {j: j + 10 for j in both}
    skeys = tuple([renamed[k] for k in side] for side in sides)
    base = {renamed[j]: data[j] for j in both}
    ctx = (x, y, radius, base.copy(), skeys, good, ref, design, bg)
    ctx[3][6] = data[center]
    full = fit(ctx, True, r.rate)
    sky = fit(ctx, False, r.rate)
    assert full is not None and sky is not None
    out = dict(**info, **full, **{"sky_" + k: v for k, v in sky.items()}, status="usable")
    for sec in ["", "40", "300", "1800"]:
        out["pass" + sec] = min(full["score" + sec], sky["score" + sec]) >= 5
    curve = []
    for j, (f, e, valid) in data.items():
        if j == center or j in both or abs(dt[j]) <= 1 or not shift:
            curve.append({"hours": dt[j], "index": m["index"][j], "j": j, "center": j == center})
    for k, a in [("", design), ("sky_", design[:, :, :3])]:
        red = {renamed[j]: residual(*data[j][:2], ref, a, bg) for j in both}
        for z in curve:
            j = z["j"]
            f, e, valid = data[j]
            red[6] = residual(f, e, ref, a, bg & valid)
            assert red[6] is not None
            score, noise, loss = contrast(red, skeys, a, e, radius <= 2)
            z.update({k + "score": score, k + "loss": loss, k + "noise": noise})
            if j == center:
                np.testing.assert_allclose(score, out[k + "score"], atol=1.0e-6)
    neighborhood = [
        min(z["score"], z["sky_score"])
        for z in curve
        if abs(z["hours"] - dt[center]) <= 35 / 60 and abs(z["index"] - m["index"][center]) == 1
    ]
    out["adjacent"] = max(neighborhood, default=np.nan)
    kernel = np.exp(-0.5 * (radius / 0.9) ** 2)
    out["expected"] = r.rate * kernel[radius <= 2].sum() / kernel.sum()
    out["ratio"] = out["loss"] / out["expected"]
    out["image_pass"] = bool(
        out["pass"]
        and out["offset"] <= 1
        and out["field_hits"] < 2
        and out["field_n"] >= 7
        and out["adjacent"] >= 3
    )
    out["depth_pass"] = 0.5 <= out["ratio"] <= 2
    for z in curve:
        z.pop("j")
    return out, curve if not shift else []


def run():
    data = []
    profiles = []
    with np.load(ROOT / "hours.npz", allow_pickle=False) as archive:
        for i, r in enumerate(subset().itertuples()):
            m = {k: archive[f"{i}_{k}"] for k in KEYS}
            for shift in range(-24, 25, 2):
                info, c = analyze(m, r, shift)
                data.append(dict(source_id=r.source_id, shift=shift, **info))
                profiles.extend(dict(source_id=r.source_id, **z) for z in c)
    d = pd.DataFrame(data)
    d.to_csv(ROOT / "hours.csv", index=False, float_format="%.13g")
    pd.DataFrame(profiles).to_csv(ROOT / "profiles.csv", index=False, float_format="%.13g")
    print(
        d[(d["shift"] == 0) | d.image_pass.eq(True)][
            [
                "source_id",
                "shift",
                "status",
                "before",
                "after",
                "score",
                "sky_score",
                "loss",
                "expected",
                "adjacent",
                "offset",
                "field_hits",
                "ratio",
                "image_pass",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(
        d[(d.status == "usable") & (d["shift"] != 0)]
        .groupby("source_id")
        .image_pass.agg(["size", "sum"])
    )


if __name__ == "__main__":
    if "--extract" in sys.argv:
        save()
    run()
