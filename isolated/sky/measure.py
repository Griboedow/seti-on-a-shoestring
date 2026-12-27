"""Independent TESS image test at fixed Gaia coordinates and two offset times."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
Y, X = np.indices((21, 21))


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def register(a, j):
    dx = int(a["x0"][j] - a["x0"][6])
    dy = int(a["y0"][j] - a["y0"][6])
    if abs(dx) + abs(dy) > 2:
        return None
    good = (X >= dx) & (Y >= dy) & (X < 21 + dx) & (Y < 21 + dy)

    def roll(key):
        return np.roll(a[key][j], (dy, dx), axis=(0, 1))

    good &= ~roll("mask")
    flux, err = roll("flux").astype(float), roll("err").astype(float)
    flux[~good] = np.nan
    return flux, err, good


def setup(a, t):
    if not a["start"][6] <= t <= a["end"][6]:
        return "no covering exposure", None
    usable = (
        (a["quality"] == 0)
        & np.isfinite(a["x"] + a["y"])
        & (np.abs(a["time"] - a["time"][6]) <= 3.5 / 24)
    )
    if not usable[6]:
        return "invalid center", None
    x, y = X - a["x"][6], Y - a["y"][6]
    r = np.hypot(x, y)
    data = {}
    for j in np.flatnonzero(usable):
        p = register(a, j)
        if p is not None and p[2][r <= 3].all():
            data[j] = p
    if 6 not in data:
        return "bad center pixels", None
    sides = ([j for j in data if j < 6], [j for j in data if j > 6])
    if min(map(len, sides)) < 4:
        return "short baseline", None
    good = np.logical_and.reduce([d[2] for d in data.values()])
    ref = np.median([data[j][0] for j in sides[0] + sides[1]], axis=0)
    gy, gx = np.gradient(ref)
    design = np.stack([np.ones_like(x), x, y, ref - np.nanmedian(ref), gx, gy], axis=-1)
    good &= np.all(np.isfinite(design), axis=2)
    if not good[r <= 2].all():
        return "invalid reference", None
    bg = good & (r > 3) & (r < 9.5)
    if bg.sum() < 100:
        return "short sky", None
    return "ok", (x, y, r, data, sides, good, ref, design, bg)


def residual(f, e, ref, design, bg):
    diff = f - ref
    use = bg.copy()
    for _ in range(3):
        if use.sum() < 50:
            return None
        m = design[use] / e[use, None]
        coef = np.linalg.lstsq(m, diff[use] / e[use], rcond=1e-10)[0]
        res = diff - design @ coef
        z = res[use] / e[use]
        use = bg & (np.abs(res / e - np.median(z)) <= 4 * max(mad(z), 1.0))
    return res, np.linalg.pinv(m.T @ m)


def contrast(d, sides, design, err, w):
    left, right = [np.array([d[j][0][w].sum() for j in side]) for side in sides]
    c1, c2 = np.median(left), np.median(right)
    var = d[6][1]
    vec = design[w].sum(axis=0)
    formal = np.sqrt(np.sum(err[w] ** 2) + max(0.0, vec @ var @ vec))
    noise = max(formal, mad(np.r_[left - c1, right - c2])) * np.sqrt(
        1 + np.pi / (2 * min(len(left), len(right)))
    )
    s = d[6][0][w].sum()
    return (min(c1, c2) - s) / noise, noise, (c1 + c2) / 2 - s


def fit(c, full, inject):
    x, y, r, data, sides, good, ref, design, bg = c
    if not full:
        design = design[:, :, :3]
    d = {j: residual(f, e, ref, design, bg) for j, (f, e, _) in data.items()}
    if any(v is None for v in d.values()):
        return None
    score, noise, loss = contrast(d, sides, design, data[6][1], r <= 2)
    out = {"score": score, "noise": noise, "loss": loss}
    f, e, _ = data[6]
    if full:
        off = []
        for ang in np.arange(8) * np.pi / 4:
            mask = np.hypot(x - 7 * np.cos(ang), y - 7 * np.sin(ang)) <= 2
            if good[mask].all():
                off.append(contrast(d, sides, design, e, mask)[0])
        flank = [d[j][0] for j in sides[0] + sides[1]]
        drop = np.median(flank, axis=0) - d[6][0]
        w = np.where(r <= 2.4, np.maximum(drop, 0), 0)
        dist = np.hypot(np.sum(x * w), np.sum(y * w)) / w.sum() if w.sum() > 0 else np.nan
        out.update(
            offset=dist,
            field_n=len(off),
            field_hits=sum(k >= 5 for k in off),
            field_max=max(off, default=np.nan),
        )
    kernel = np.exp(-0.5 * (r / 0.9) ** 2)
    for sec in (30, 40, 300, 1800):
        fake = f - inject * sec / 1800 * kernel / kernel.sum()
        d[6] = residual(fake, e, ref, design, bg)
        if d[6] is None:
            return None
        out[f"score{sec}"] = contrast(d, sides, design, e, r <= 2)[0]
    return out


def analyze(a, t, rate):
    status, c = setup(a, t)
    if status != "ok":
        return {"status": status}
    full = fit(c, True, rate)
    sky = fit(c, False, rate)
    if full is None or sky is None:
        return {"status": "fit error"}
    out = dict(status="usable", **full, **{"sky_" + k: v for k, v in sky.items()})
    for label in ("", "30", "40", "300", "1800"):
        out["pass" + label] = min(full["score" + label], sky["score" + label]) >= 5
    return out


def measure(folder):
    d = pd.read_csv(folder / "ranked.csv").set_index("source_id")
    a = pd.read_csv(folder / "attempts.csv")
    cubes = {}
    if (a.cube >= 0).any():
        with np.load(folder / "frames.npz", allow_pickle=False) as f:
            cubes = dict(f)
    results = []
    for q in a.itertuples():
        r = d.loc[q.source_id]
        c = r.bp_rp
        mag = r.phot_g_mean_mag - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473
        rate = 10 ** (0.4 * (20.44 - mag)) * r.g_loss
        score = {"status": "unavailable"}
        if q.cube >= 0:
            z = {k: v[q.cube] for k, v in cubes.items()}
            t = r.tdb + q.shift
            score = analyze(z, t, rate)
            score["edge_seconds"] = 86400 * min(t - z["start"][6], z["end"][6] - t)
            score["timing_edge"] = score["edge_seconds"] < 3
            if score["status"] == "usable":
                score["profile"] = (
                    score["pass"]
                    and score["offset"] <= 1
                    and score["field_hits"] < 2
                    and score["field_n"] == 8
                    and not score["timing_edge"]
                )

        results.append(
            dict(source_id=q.source_id, transit_id=q.transit_id, shift=q.shift, rate=rate, **score)
        )
    x = pd.DataFrame(results)
    x.to_csv(folder / "scores.csv", index=False, float_format="%.12g")
    print(pd.crosstab(x.status, x["shift"]))
    if "score" in x:
        print(
            x[x["shift"] == 0][
                ["source_id", "score", "sky_score", "field_hits", "offset", "pass"]
            ].to_string(index=False)
        )
    return x


if __name__ == "__main__":
    measure(
        ROOT.parent / "january"
        if "--january" in sys.argv
        else (ROOT.parent / "gaia" if "--targeted" in sys.argv else ROOT)
    )
