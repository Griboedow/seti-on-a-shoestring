"""Verify image hashes, exposure alignment and the sky-only measurement independently."""

from pathlib import Path

import numpy as np
import pandas as pd
from cutouts import digest

ROOT = Path(__file__).resolve().parent


def scatter(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def sky(p):
    # All TESScut windows use fixed integer coordinates for a sector.
    assert len(set(p["x0"])) == len(set(p["y0"])) == 1
    y, x = np.mgrid[:21, :21]
    x = x - p["x"][6]
    y = y - p["y"][6]
    rad = np.sqrt(x * x + y * y)
    ap = rad <= 2
    where = [
        i
        for i in range(13)
        if p["quality"][i] == 0
        and abs(p["time"][i] - p["time"][6]) <= 3.5 / 24
        and not p["mask"][i][rad <= 3].any()
    ]
    left = [i for i in where if i < 6]
    right = [i for i in where if i > 6]
    assert min(len(left), len(right)) >= 4 and 6 in where
    flux = np.where(p["mask"], np.nan, p["flux"].astype(float))
    ref = np.median(flux[left + right], axis=0)
    good = np.isfinite(ref) & ~np.any(p["mask"][where], axis=0)
    for partial in np.gradient(ref):
        good &= np.isfinite(partial)
    annulus = (rad > 3) & (rad < 9.5) & good
    design = np.dstack((np.ones_like(x), x, y))
    result = {}
    for j in where:
        use = annulus.copy()
        delta = flux[j] - ref
        err = p["err"][j].astype(float)
        for _ in range(3):
            a = design[use] / err[use, None]
            inv = np.linalg.inv(a.T @ a)
            coeff = inv @ a.T @ (delta[use] / err[use])
            rem = delta - np.einsum("ijk,k->ij", design, coeff)
            z = rem[use] / err[use]
            use = annulus & (abs(rem / err - np.median(z)) <= 4 * max(1.0, scatter(z)))
        result[j] = rem[ap].sum()
        if j == 6:
            v = design[ap].sum(axis=0)
            noise = np.sqrt(np.sum(err[ap] ** 2) + v @ inv @ v)
    sides = [np.array([result[j] for j in k]) for k in (left, right)]
    sigma = scatter(np.concatenate([g - np.median(g) for g in sides]))
    sigma = max(noise, sigma) * np.sqrt(1 + np.pi / (2 * min(len(left), len(right))))
    return (min(map(np.median, sides)) - result[6]) / sigma


def verify(w):
    ranked = pd.read_csv(w / "ranked.csv").set_index("source_id")
    a = pd.read_csv(w / "attempts.csv")
    s = pd.read_csv(w / "scores.csv")
    assert set(a.source_id) == set(ranked.index)
    assert a.groupby("source_id")["shift"].apply(lambda x: sorted(x) == [-1, 0, 1]).all()
    assert (
        len(s) == len(a) == len(s.merge(a, on=["source_id", "transit_id", "shift"], validate="1:1"))
    )
    a = a[a.cube >= 0]
    if a.empty:
        return
    img = pd.read_csv(w / "images.csv")
    with np.load(w / "frames.npz", allow_pickle=False) as ff:
        cubes = dict(ff)
    assert set(a.cube) == set(range(len(cubes["flux"])))
    assert len(img) == len(a) * 13
    n = 0
    for q in a.itertuples():
        p = {k: v[q.cube] for k, v in cubes.items()}
        d = img[img.cube == q.cube].sort_values("offset")
        assert d.offset.tolist() == list(range(-6, 7))
        assert set(d.transit_id) == {q.transit_id} and set(d.source_id) == {q.source_id}
        assert d.sha256.tolist() == [digest(p, j) for j in range(13)]
        assert d.quality.tolist() == p["quality"].tolist()
        assert d["index"].tolist() == p["index"].tolist()
        for k in ["start", "end"]:
            np.testing.assert_allclose(d[k], p[k], atol=1.0e-10, rtol=0, equal_nan=True)
        row = s[(s.source_id == q.source_id) & (s["shift"] == q.shift)].iloc[0]
        if row.status != "usable":
            continue
        n += 1
        sec = abs(p["time"][6] - ranked.at[q.source_id, "tdb"] - q.shift) * 86400
        assert sec <= 900.01 and p["quality"][6] == 0
        np.testing.assert_allclose(row.edge_seconds, 900 - sec, atol=1.0e-5)
        score = sky(p)
        np.testing.assert_allclose(score, row.sky_score, atol=1e-5, rtol=1e-6)
        for label in ("", "30", "40", "300", "1800"):
            assert row["pass" + label] == (min(row["score" + label], row["sky_score" + label]) >= 5)
    print(w.name, len(img), "frame rows checked,", n, "usable scores independently reproduced")


if __name__ == "__main__":
    for w in [ROOT, ROOT.parent / "january", ROOT.parent / "gaia"]:
        if (w / "attempts.csv").exists():
            verify(w)
