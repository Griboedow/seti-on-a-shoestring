"""Full tile and time-scale selection after adding controlled pulse trains."""
import numpy as np

from screen import (SCALES, csv_out, decision, groups, load, locked, read, scores,
                    select, tile_score)

CASES = (("coded", 4.5), ("coded", 6), ("coded", 8),
         ("shuffled", 8), ("periodic", 8), ("both", 8))


def arrivals(scale, seed, mode):
    rng = np.random.default_rng(seed)
    start = rng.uniform(1, scale + 1)
    if mode == "periodic":
        times = np.arange(start, 2048, 1.5*scale)
        times = times + rng.integers(-1, 2, size=len(times))
    else:
        u = rng.random()
        times = [start]
        while True:
            nxt = times[-1] + scale*(1 + u)
            if nxt >= 2047.5:
                break
            times.append(nxt)
            u = .7*(1-abs(2*u-1)) + .3*int(rng.integers(2))
        if mode == "shuffled":
            times = np.r_[start, start + np.cumsum(rng.permutation(np.diff(times)))]
    pos = np.rint(times).astype(int)
    return pos[(pos >= 0) & (pos < 2048)]


def trial(data, background, seq, trial_index, mode, strength):
    tile = (11*seq + 7*trial_index) % 32
    k = trial_index % len(SCALES)
    scale = SCALES[k]
    valid, matches, hits = (a.copy() for a in background)
    for scan in range(6) if mode == "both" else (0, 2, 4):
        x = data[scan, :, tile].copy()
        for w in range(4):
            seed = [4391, seq, trial_index, scan, w]
            x[w, arrivals(scale, seed, mode)] += strength
        _, matches[scan, tile], hits[scan, tile], _, _ = tile_score(x, seq, scan, tile)
    cell = select(valid, matches, hits)
    outcome = decision(valid[2:], matches[2:], cell)
    return dict(trial=trial_index, mode=mode, rms=strength, tile=tile, scale=scale,
                covered=int(valid[:, tile].all()), picked=int(cell == (tile, k)),
                passed=int(outcome == "pass"), recovered=int(cell == (tile, k) and outcome == "pass"))


def run():
    locked()
    reduced = {r["key"]: r["reduction_sha256"] for r in read("discovery.csv") + read("later.csv")}
    values = []
    for seq, star, base, headers in groups():
        data = np.stack([load(base, hdr, reduced[hdr["key"]])[0] for hdr in headers])
        bg = [scores(x, seq, scan)[:3] for scan, x in enumerate(data)]
        background = tuple(np.stack(col) for col in zip(*bg, strict=True))
        for mode, strength in CASES:
            for j in range(10):
                values.append(dict(sequence=seq, target=star,
                                   **trial(data, background, seq, j, mode, strength)))
    csv_out("injections.csv", values)
    for mode, strength in CASES:
        rows = [r for r in values if (r["mode"], r["rms"]) == (mode, strength)]
        print(mode, strength, "attempts", len(rows), "covered", sum(r["covered"] for r in rows),
              "picked", sum(r["picked"] for r in rows), "passed", sum(r["passed"] for r in rows),
              "recovered", sum(r["recovered"] for r in rows))


if __name__ == "__main__":
    run()
