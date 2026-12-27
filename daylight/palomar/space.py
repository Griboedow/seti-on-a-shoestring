"""Frozen core and flank windows, comparisons, and shifted injections."""

import sys
import warnings

import numpy as np
import pandas as pd
from acquire import PRIOR, ROOT, SCR
from search import write

sys.path.insert(0, str(PRIOR))
from aperture import extract, references


def bin_data(t, f, e, r):
    # Three six-hour grids. Two are exactly aligned with the endpoints.
    center = (r.btjd1 + r.btjd2) / 2
    first = int(np.floor((min(center, t.min()) - center) * 4)) - 25
    last = int(np.ceil((max(center, t.max()) - center) * 4)) + 26
    data = []
    for group, origin in [("middle", center), ("left", r.btjd1), ("right", r.btjd2)]:
        k = np.arange(first, last)
        times = origin + 0.25 * (k + 0.5)
        j = np.searchsorted(t, origin + 0.25 * np.arange(first, last + 1))
        n = np.diff(j)
        flux = np.full(len(n), np.nan)
        err = flux.copy()
        for u in np.flatnonzero(n >= 54):
            sl = slice(j[u], j[u + 1])
            flux[u] = np.median(f[sl])
            err[u] = np.sqrt(np.pi / 2 * np.sum(e[sl] ** 2)) / n[u]
        data.append(
            pd.DataFrame(
                {"grid": group, "k": k, "time": times, "n": n, "flux": flux, "err": err}
            )
        )
    return pd.concat(data, ignore_index=True)


def blocks(tab, grid, steps, k):
    d = tab[tab.grid == grid]
    which = steps[:, None] + np.array(k)[None, :] - d.k.min()
    inside = (which >= 0) & (which < len(d))
    ix = which.clip(0, len(d) - 1)
    return tuple(np.where(inside, v[ix], np.nan) for v in [d.flux.values, d.err.values])


def test(r, tab, steps, insert):
    left, el = blocks(tab, "left", steps, range(-20, -4))
    right, er = blocks(tab, "right", steps, range(4, 20))
    core, ec = blocks(tab, "middle", steps, range(-4, 4))
    core = core * (1 - insert)
    n1, n2, n3 = [np.isfinite(b).sum(axis=1) for b in (left, right, core)]
    med = lambda a: np.nanmedian(a, axis=1)
    m1, m2 = med(left), med(right)
    base = 0.5 * (m1 + m2)
    good = (n1 >= 4) & (n2 >= 4) & (n3 >= 6) & (base > 0)
    flank = np.c_[left, right]
    scaled = 1.4826 * med(abs(flank - med(flank)[:, None]))
    formal = med(np.c_[el, er, ec])
    sigma = np.maximum(scaled, formal)
    err = sigma * np.sqrt(np.pi / 2 * (1 / n3 + 0.25 / n1 + 0.25 / n2))
    loss = 1 - med(core) / base
    z = (base - med(core)) / err
    target = insert or min(r.depth1, r.depth2)
    rel = 1 - core / base[:, None]
    dim = (rel >= 0.25 * target).sum(axis=1)
    bright = (rel <= 0.01).sum(axis=1)
    hit = good & (loss >= 0.40 * target) & (z >= 5) & (dim >= 6) & (bright == 0)
    return pd.DataFrame(
        {
            "offset": steps,
            "insert": insert,
            "support": good,
            "left": n1,
            "right": n2,
            "core": n3,
            "baseline": base,
            "flank1": m1,
            "flank2": m2,
            "noise": sigma,
            "loss": loss,
            "z": z,
            "low": dim,
            "returns": bright,
            "passed": hit,
        }
    )


def image_check(r, m, sky, x, y):
    # Positive half-peak centroid in the full 15x15 field, not restricted
    # to the target. Without a temporal signal this position is meaningless.
    t = m["time"]
    frames = (m["quality"] == 0) & np.isfinite(sky)
    center = (r.btjd1 + r.btjd2) / 2

    def stack(lo, hi):
        ok = frames & (t >= lo) & (t < hi)
        return np.nanmedian(m["flux"][ok] - sky[ok, None, None], axis=0)

    diff = 0.5 * (
        stack(r.btjd1 - 5, r.btjd1 - 1) + stack(r.btjd2 + 1, r.btjd2 + 5)
    ) - stack(center - 1, center + 1)
    v, u = np.indices(diff.shape)
    w = np.where(diff >= 0.5 * np.nanmax(diff), diff, 0).clip(0)
    dx = np.sum(w * u) / w.sum() - x
    dy = np.sum(w * v) / w.sum() - y
    return diff, dx, dy


def evaluate(r, m):
    x, y = float(m["x"]), float(m["y"])
    t, q = m["time"], m["quality"]
    assert np.all(np.diff(t) > 0)
    net, err, sky, _ = extract(m["flux"], m["error"], x, y)
    field, peers = references(m["flux"], m["error"], q, x, y)
    center = (r.btjd1 + r.btjd2) / 2
    attempts = []
    observations = []
    injections = []
    dx, dy = np.nan, np.nan
    diff = np.full_like(field, np.nan)
    for idx, (u, v, f, e) in enumerate([(x, y, net, err)] + peers):
        good = (q == 0) & np.isfinite(f) & np.isfinite(e)
        d = bin_data(t[good], f[good], e[good], r)
        observations.append(d.assign(rank=r.rank, ap=idx))
        row = test(r, d, np.array([0]), 0.0).iloc[0].to_dict()
        baseline = row["baseline"]
        md = d[(d.grid == "middle") & (d.time >= r.btjd1) & (d.time < r.btjd2)]
        endpoints = []
        for when in (r.btjd1, r.btjd2):
            ok = good & (abs(t - when) < 0.125)
            endpoints.append(
                1 - np.median(f[ok]) / baseline if ok.sum() >= 54 else np.nan
            )
        row.update(
            rank=r.rank,
            ap=idx,
            x=u,
            y=v,
            n_good=good.sum(),
            total=len(t),
            span_bins=len(md),
            span_valid=md.flux.count(),
            span_back=int((md.flux >= 0.99 * baseline).sum()),
            near1=endpoints[0],
            near2=endpoints[1],
        )
        if not row["support"]:
            for key in ["loss", "z", "near1", "near2", "returns", "low", "span_back"]:
                row[key] = np.nan
        if idx == 0:
            row["peak_e_s"] = np.nanmax(
                field[
                    round(v) - 1 : round(v) + 2,
                    round(u) - 1 : round(u) + 2,
                ]
            )
            row["sky_e_s"] = np.nanmedian(sky[good])
            shifts = np.arange(
                int(np.ceil((t.min() - center + 1) * 4)),
                int(np.floor((t.max() - center - 1) * 4)) + 1,
            )
            for depth in [0.0, 0.10, 0.20]:
                sim = test(r, d, shifts, depth)
                injections.append(
                    {
                        "rank": r.rank,
                        "insert": depth,
                        "tried": len(sim),
                        "first": shifts[0],
                        "last": shifts[-1],
                        "supported": sim.support.sum(),
                        "passed": sim.passed.sum(),
                    }
                )
            if row["support"]:
                diff, dx, dy = image_check(r, m, sky, x, y)
        attempts.append(row)
    attempts[0].update(dx=dx, dy=dy)
    return (
        pd.DataFrame(attempts),
        pd.concat(observations, ignore_index=True),
        pd.DataFrame(injections),
        np.stack([field, diff]),
    )


def main():
    n = pd.concat(
        [pd.read_csv(ROOT / k) for k in ("nominations.csv", "short_nominations.csv")],
        ignore_index=True,
    )
    results = []
    for r in n.itertuples(index=False):
        p = SCR / f"m{r.rank}.npz"
        if not p.exists():
            continue
        with np.load(p) as data, warnings.catch_warnings():
            m = {k: data[k] for k in data.files}
            warnings.simplefilter("ignore", RuntimeWarning)
            results.append(evaluate(r, m))
    out, windows, sims, images = zip(*results)
    for groups, file in [(out, "space"), (windows, "bins"), (sims, "translations")]:
        table = pd.concat(groups, ignore_index=True)
        if file == "bins":
            table = table[table.n > 0]
        write(table, file)
    np.savez_compressed(
        ROOT / "stacks.npz",
        rank=[b["rank"].iloc[0] for b in out],
        images=np.array(images),
    )
    print(pd.concat(out).round(3).to_string(index=False))
    print(pd.concat(sims).groupby("insert").sum())


if __name__ == "__main__":
    main()
