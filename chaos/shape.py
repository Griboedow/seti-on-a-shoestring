"""Second-stage waveform diagnostic on injections in eligible pilot fields."""
import numpy as np

from archive import HERE, CACHE, read, save
from inject import signal
from pairs import LAGS, choose, normalize, scores, scan_scores, validate
from survey import coordinates, keys_for, verify_lock


def fold(x):
    a, b = x[..., :-1], x[..., 1:]
    f = (normalize(-np.abs(a)) * normalize(b)).mean(-1)
    r = (normalize(-np.abs(b)) * normalize(a)).mean(-1)
    return np.minimum(f, f - r)


def benchmark(star, groups):
    keys = keys_for(groups, True) + keys_for(groups, False)
    assert len(keys) == 6
    observed, original = [], []
    for k in keys:
        with np.load(CACHE / (k + "_reduced.npz")) as d:
            observed.append(d["x"])
            original.append(d["mat"])
    for tile in range(32):
        j = tile % 4
        x = np.stack(observed)[:, :, tile, :]
        for kind in ("tent", "copied_noise"):
            seed = [71053, int(star[3:]), tile]
            wave = signal(12, LAGS[j], seed, kind).reshape(x[::2].shape)
            for amp, shift in ((.5, 0), (1., 0), (2., 0), (1., .5)):
                injection = wave.copy()
                if shift:
                    injection[..., :-1] = (wave[..., :-1] + wave[..., 1:]) / 2
                y, matrices = x.copy(), np.stack(original)
                y[::2] = normalize(y[::2] + amp*injection)
                matrices[::2, tile] = scan_scores(scores(y[::2]).swapaxes(0, 1))
                pairs = matrices.reshape(3, 2, 32, 4)
                best = choose(pairs[:1])
                found = best == (tile, j) and validate(pairs[1:], best)["outcome"] == "pass"
                q = scan_scores(fold(y[2:]).T)
                on, off = q[::2].min(), q[1::2].max()
                yield dict(star=star, tile=tile, lag=LAGS[j], model=kind, rms=amp, offset=shift,
                           pair=int(found), min_target=on, max_control=off,
                           both=int(found and on >= .10 and off < .10))


def main():
    verify_lock()
    targets = [r["star"] for r in read(HERE / "validation.csv")
               if r["mode"] == "quantized" and int(r["eligible"]) >= 120]
    assert set(targets) == {"HIP118212", "HIP62207"}
    samples = coordinates()
    rows = [r for star in targets for r in benchmark(star, samples[star])]
    save(HERE / "shape_trials.csv", rows)
    for key in sorted({(r["model"], r["rms"], r["offset"]) for r in rows}):
        sub = [r for r in rows if (r["model"], r["rms"], r["offset"]) == key]
        print(*key, len(sub), sum(r["pair"] for r in sub), sum(r["both"] for r in sub))


if __name__ == "__main__":
    main()
