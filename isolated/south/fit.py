"""Find an eclipse clock constrained to cover the Gaia epoch, with that day masked."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from phot import ROOT, clean

GAIA = 1507.059724
GRID = 144


def events(t, z, cad, mid, width, sign):
    edges = np.searchsorted(t, np.column_stack((mid - width / 2, mid + width / 2)))
    lo, hi = edges.T
    count = hi - lo
    seconds = cad[np.minimum(lo, len(t) - 1)]
    ok = count * seconds >= width * 86400 * 0.5 - 0.01
    acc = np.vstack((np.zeros((1, 2)), np.cumsum(np.clip(sign * z, -15, 15), axis=0)))
    total = acc[hi] - acc[lo]
    return np.where(ok[:, None], total, 0), count * ok


def setup(d):
    return d.bjd.to_numpy(), d[["large_z", "small_z"]].to_numpy(), d.seconds.to_numpy()


def evaluate(input_data, p, epoch, width, sign):
    t, z, cad = input_data
    mid = epoch + p * np.arange(np.floor((t[0] - epoch) / p), np.ceil((t[-1] - epoch) / p) + 1)
    total, n = events(t, z, cad, mid, width, sign)
    strength = np.min(total, axis=1)
    q = strength / np.sqrt(np.maximum(n, 1))
    positive = np.maximum(strength, 0)
    ratio = positive.max() / positive.sum() if positive.sum() else 1.0
    stat = np.min(total.sum(0)) / np.sqrt(max(n.sum(), 1))
    return {
        "period": p,
        "epoch": epoch,
        "width": width,
        "sign": sign,
        "covered": sum(n > 0),
        "points": n.sum(),
        "supported": sum(q >= 3),
        "stat": stat,
        "share": ratio,
    }, pd.DataFrame({"time": mid, "n": n, "score": q})


def run_grid(job):
    hr, sign = job
    raw = clean(pd.read_csv(ROOT / "train.csv.gz"))
    input_data = setup(raw[abs(raw.bjd - GAIA) > 1])
    width = hr / 24
    t, z, cad = input_data
    # Compute once on a 10-minute grid. The trial clock may be well off that grid.
    largest = int(np.ceil(max(GAIA - t.min(), t.max() - GAIA))) + 1
    grid = GAIA + np.arange(-largest * GRID, largest * GRID + 1) / GRID
    total, n = events(t, z, cad, grid, width, sign)
    hit = total.min(axis=1) / np.sqrt(np.maximum(1, n)) >= 3
    periods = np.geomspace(1, 120, int(np.ceil(largest * 48 * np.log(120))) + 1)
    pool = []
    for offset in [-0.48, -0.25, 0, 0.25, 0.48]:
        epoch = GAIA + width * offset
        sums = np.zeros((len(periods), 2))
        nn = np.zeros(len(periods), int)
        counts = np.zeros(len(periods), int)
        for k in range(-largest, largest + 1):
            if k == 0:
                continue
            lim = GAIA - t[0] + width if k < 0 else t[-1] - GAIA + width
            h = np.searchsorted(periods, lim / abs(k), side="right")
            if h < 1:
                continue
            j = np.rint((k * periods[:h] + epoch - GAIA) * GRID).astype(int) + largest * GRID
            sums[:h] += total[j]
            nn[:h] += n[j]
            counts[:h] += hit[j]
        score = np.where(counts >= 2, sums.min(axis=1) / np.sqrt(np.maximum(nn, 1)), -np.inf)
        chosen = []
        for j in np.argsort(-score):
            if not np.isfinite(score[j]):
                break
            if any(abs(periods[j] / periods[k] - 1) * largest < width / 2 for k in chosen):
                continue
            chosen.append(j)
            if len(chosen) >= 12:
                break
        for j in chosen:
            for delta in np.linspace(-1, 1, 7):
                p = periods[j] * (1 + delta / (48 * largest))
                row, _ = evaluate(input_data, p, epoch, width, sign)
                if row["supported"] >= 2 and row["share"] <= 0.75:
                    pool.append(row)
    result = []
    for q in sorted(pool, key=lambda a: -a["stat"]):
        if any(abs(r["period"] / q["period"] - 1) * largest < width / 2 for r in result):
            continue
        result.append(q)
        if len(result) == 10:
            break
    print(hr, sign, len(result), flush=True)
    return result


def run():
    jobs = [(h, s) for s in (1, -1) for h in range(2, 7)]
    with ProcessPoolExecutor(3) as pool:
        result = [v for part in pool.map(run_grid, jobs) for v in part]
    q = pd.DataFrame(result).sort_values(["sign", "stat"], ascending=[False, False])
    q.to_csv(ROOT / "trials.csv", index=False, float_format="%.16g")
    locked = q.groupby("sign", sort=False).head(1)
    locked.to_csv(ROOT / "locked.csv", index=False, float_format="%.16g")
    print(locked.to_string(index=False), flush=True)
    raw = clean(pd.read_csv(ROOT / "train.csv.gz"))
    t = setup(raw[abs(raw.bjd - GAIA) > 1])
    best = locked[locked.sign == 1].iloc[0]
    _, centers = evaluate(t, best.period, best.epoch, best.width, 1)
    centers = centers[centers.n >= 1]
    centers.to_csv(ROOT / "training_times.csv", index=False, float_format="%.14g")
    print(centers.nlargest(10, "score").to_string(index=False))


if __name__ == "__main__":
    run()
