"""Use only out-of-sector training curves for an untargeted box search."""

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares
from download import ROOT
from series import standardize

DURATIONS = np.array([1.5, 3, 5, 8]) / 24


def vectors(g, sign):
    t = g.bjd.to_numpy()
    z = sign * np.clip(g[["large_z", "small_z"]].to_numpy(), -20, 20)
    return t, z


def sample(t, z, p, epoch, width):
    n = np.rint((t - epoch) / p).astype(int)
    return n, np.abs(t - epoch - p * n) <= width / 2


def score(t, z, p, epoch, width):
    n, ok = sample(t, z, p, epoch, width)
    cycles, rev, count = np.unique(n[ok], return_inverse=True, return_counts=True)
    if not len(cycles):
        return {}
    sums = np.stack([np.bincount(rev, weights=w[ok]) for w in z.T])
    two = count >= 2
    hits = two & (np.min(sums, axis=0) >= 3 * np.sqrt(count))
    pos = np.maximum(0, np.min(sums, axis=0))
    return {
        "period": p,
        "epoch": epoch,
        "width": width,
        "n": int(ok.sum()),
        "conjunctions": two.sum(),
        "supported": hits.sum(),
        "score": sums.sum(axis=1).min() / np.sqrt(ok.sum()),
        "fraction": pos.max() / pos.sum() if pos.sum() > 0 else 1.0,
    }


def train(g, sign):
    t, z = vectors(g, sign)
    span = np.ptp(t)
    count = int(np.ceil(np.log(100) * span * 72)) + 1
    periods = np.geomspace(1, 100, count)
    b = BoxLeastSquares(t, -z[:, 0])
    result = b.power(periods, DURATIONS, objective="snr", oversample=6)
    idx = []
    for j in np.argsort(-result.power):
        if any(abs(periods[j] / periods[k] - 1) * span < 0.10 for k in idx):
            continue
        idx.append(j)
        if len(idx) == 40:
            break
    ranked = []
    for j in idx:
        p0 = periods[j]
        c = result.transit_time[j]
        base = c + round((np.median(t) - c) / p0) * p0
        # Short local grid. Keep the BLS duration, refine the center and drift.
        best = None
        for frac in np.linspace(-1, 1, 7):
            p = p0 * (1 + frac * (1 / 72) / span)
            for phase in np.linspace(-1, 1, 7):
                epoch = base + phase / 96
                f = score(t, z, p, epoch, result.duration[j])
                if not f or f["supported"] < 2 or f["fraction"] > 0.8:
                    continue
                if best is None or f["score"] > best["score"]:
                    best = f
        if best is not None:
            ranked.append(dict(**best, raw=result.power[j]))
    return sorted(ranked, key=lambda a: -a["score"])


def one(arg):
    tic, g, sign = arg
    result = train(g, sign)
    print(tic, sign, len(g), "fits", len(result), result[:1], flush=True)
    return [dict(tic=tic, sign=sign, rank=k, **r) for k, r in enumerate(result, 1)]


def run():
    from concurrent.futures import ProcessPoolExecutor

    d = standardize(pd.read_csv(ROOT / "train.csv.gz"))
    mask = pd.read_csv(ROOT / "sectors.csv")
    actual = (
        d[["tic", "sector"]].drop_duplicates().merge(mask, on=["tic", "sector"], validate="1:1")
    )
    assert not actual.test.any() and (actual.sector != actual.discovery).all()
    jobs = [
        (tic, g, sign) for tic, g in d.groupby("tic") for sign in (1, -1) if g.sector.nunique() >= 2
    ]
    with ProcessPoolExecutor(3) as pool:
        out = [f for items in pool.map(one, jobs) for f in items]
    q = pd.DataFrame(out)
    q.to_csv(ROOT / "peaks.csv", index=False, float_format="%.16g")
    if not q.empty:
        q[q["rank"] == 1].to_csv(ROOT / "locked.csv", index=False, float_format="%.16g")


if __name__ == "__main__":
    run()
