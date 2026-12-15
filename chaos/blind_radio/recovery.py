"""Inject integrated, off-grid pairs into the recorded normalized envelopes."""
from concurrent.futures import ProcessPoolExecutor

from search import HERE, groups, load, save, verify_lock
from clock_bank import H, N, TILES, pooled, choose, judge, scores
from inject import tent
from pairs import normalize
import numpy as np

PLACEMENTS = list(zip((0, 9, 18, 27, 35, 44, 53, 62),
                      (7.31, 9.73, 15.48, 20.23, 26.86, 37.41, 47.73, 61.19)))
CASES = [("tent", .5), ("tent", 1.), ("copied_noise", 1.),
         ("unpaired", 1.), ("both_directions", 1.), ("clock_shift", 1.)]


def waveform(n, h, kind, seed):
    """Analytic box integration over chips of noninteger duration and phase."""
    m = round(h)
    duration = h / m
    rng = np.random.default_rng(seed)
    phase = rng.uniform(0, 2*m, size=(n, 1))
    edges = np.arange(2049) / duration + phase
    ind = edges.astype(int)
    chips = np.arange(ind.max() + 1)
    if kind != "unpaired":
        chips = (chips // (2*m))*m + chips % m
    size = int(chips.max()) + 1
    ref = (rng.random((n, size)) if kind in ("copied_noise", "unpaired")
           else tent(n, size, rng))
    levels = (ref[:, chips] - .5) * np.sqrt(12)
    integral = np.c_[np.zeros(n), np.cumsum(levels, axis=1)]
    values = (np.take_along_axis(integral, ind, axis=1)
              + (edges - ind) * np.take_along_axis(levels, ind, axis=1))
    return duration * np.diff(values, axis=1)


def error(h):
    return np.maximum(abs(H - h), abs(N/(2*H) - N/(2*h)))


def trial(star, data, base, tile, h, kind, rms):
    sampled = base.copy()
    sl = slice(max(0, tile-1), min(TILES, tile+2))
    weight = 1 - .5 * abs(np.arange(TILES)[sl] - tile)
    scan = slice(None, None, 1 if kind == "both_directions" else 2)
    # Split, scan, overlapping tile, window, time.
    block = data[:, scan, sl]
    wave = []
    for split in (0, 1):
        half = h * 1.01 if split and kind == "clock_shift" else h
        x = waveform(block.shape[1] * 4, half, kind, [8313, int(star[3:]), tile, split])
        wave.append(x.reshape(block.shape[1], 1, 4, 2048))
    noisy = normalize(block + rms * weight[None, None, :, None, None] * np.stack(wave))
    sampled[:, scan, sl] = scores(noisy)
    discovery, followup = map(pooled, sampled)
    winner = choose(discovery)
    oracle = (tile, int(np.argmin(error(h))))
    coverage = int(discovery[0].sum())
    fixed = judge(followup, oracle, coverage)
    result = judge(followup, winner, coverage)
    match = winner[0] == tile and error(h)[winner[1]] <= .5
    found = result["outcome"] == "pass"
    return dict(star=star, tile=tile, h=h, model=kind, rms=rms,
                selected_tile=winner[0], selected_h=H[winner[1]],
                available=int(discovery[0][tile] and fixed["outcome"] != "unavailable"),
                known=int(fixed["outcome"] == "pass"), selected=int(match),
                recovered=int(match and found), other_pass=int(not match and found))


def run_star(item):
    star, seq = item
    data = np.stack([load(seq, split, "x") for split in ("old", "new")])
    base = np.stack([load(seq, split) for split in ("old", "new")])
    return [trial(star, data, base, tile, h, kind, rms)
            for tile, h in PLACEMENTS for kind, rms in CASES]


def summarize(rows):
    for kind, rms in CASES:
        subset = [r for r in rows if r["model"] == kind and float(r["rms"]) == rms]
        counts = {k: sum(int(r[k]) for r in subset)
                  for k in ("available", "known", "selected", "recovered", "other_pass")}
        yield dict(model=kind, rms=rms, trials=len(subset), **counts)


if __name__ == "__main__":
    verify_lock()
    trials = []
    with ProcessPoolExecutor(3) as pool:
        for result in pool.map(run_star, groups()):
            trials.extend(result)
            print(len(trials), result[0]["star"], flush=True)
    save(HERE / "trials.csv", trials)
    summary = list(summarize(trials))
    save(HERE / "recovery.csv", summary)
    for row in summary:
        print(row)
