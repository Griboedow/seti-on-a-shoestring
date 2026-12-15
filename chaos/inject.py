"""Replay selection and validation with signals added to measured tile envelopes."""
import numpy as np

from archive import HERE, CACHE, save
from pairs import LAGS, NT, choose, normalize, scan_scores, scores, statistics, validate
from survey import coordinates, keys_for, verify_lock

CONDITIONS = [("tent", a) for a in (.25, .5, 1., 2.)] + [
    ("copied_noise", 1.), ("unpaired", 1.), ("both_directions", 1.), ("slow_clock", 1.)]


def tent(n, size, rng):
    """Triangular projection of a binary shift, retaining 32 fresh bits per point.

    Shifted windows of one long seed avoid collapse of a finite-precision orbit.
    """
    bits = rng.integers(0, 2, size=(n, size + 31), dtype=np.uint8)
    u = np.zeros((n, size))
    for i in reversed(range(32)):
        u += bits[:, i:i+size]
        u *= .5
    return 1 - np.abs(2*u - 1)


def signal(n, lag, seed, kind):
    """Independent random phase per window, with a different reference per pair."""
    rng = np.random.default_rng(seed)
    phase = rng.integers(2*lag, size=(n, 1))
    if kind == "unpaired":
        return normalize(rng.random((n, NT)))
    size = NT//2 + 2*lag
    ref = rng.random((n, size)) if kind == "copied_noise" else tent(n, size, rng)
    t = np.arange(NT)[None, :] + phase
    if kind == "slow_clock":
        # A stretched chip train sampled at the nominal times, no interpolation.
        t = np.floor(t / 1.01).astype(int)
    index = (t // (2*lag))*lag + t % lag
    return normalize(np.take_along_axis(ref, index, axis=1))


def inject_tile(background, orig, tile, lag, seed, kind, amplitude):
    """Recompute all four lag scores on the affected tile."""
    changed = orig.copy()
    take = slice(None) if kind == "both_directions" else slice(0, None, 2)
    x = background[take]
    wave = signal(len(x)*4, lag, seed, kind).reshape(x.shape)
    windows = scores(normalize(x + amplitude * wave))
    changed[take, tile, :] = scan_scores(windows.swapaxes(0, 1))
    return changed


def trials(star, groups):
    a = keys_for(groups, True)
    b = keys_for(groups, False)
    envelopes, original = [], []
    for key in a + b:
        with np.load(CACHE / (key + "_reduced.npz"), allow_pickle=False) as f:
            envelopes.append(f["x"])
            original.append(f["mat"])
    x, ref = np.stack(envelopes), np.stack(original)
    split = len(a)//2
    for tile in range(32):
        j = tile % len(LAGS)
        lag = LAGS[j]
        seed = [71053, int(star[3:]), tile]
        for kind, amp in CONDITIONS:
            new = inject_tile(x[:, :, tile], ref, tile, lag, seed, kind, amp)
            array = new.reshape(-1, 2, 32, len(LAGS))
            train, test = array[:split], array[split:]
            chosen = choose(train)
            candidate = validate(test, chosen)
            available = (statistics(train)[0][tile, j] and statistics(test)[0][tile, j]
                         and candidate["eligible"] >= 120)
            won = chosen == (tile, j)
            passed = candidate["outcome"] == "pass"
            yield dict(star=star, tile=tile, lag=lag, model=kind, rms=amp,
                       eligible=int(available), selected=int(won), recovered=int(won and passed),
                       unrelated_pass=int(not won and passed))


def run():
    verify_lock()
    rows = []
    for star, groups in coordinates().items():
        rows.extend(trials(star, groups))
        print(star, len(rows), flush=True)
    save(HERE / "injections.csv", rows)
    totals = []
    for subset in ["all", *coordinates()]:
        for kind, amp in CONDITIONS:
            found = [r for r in rows if r["model"] == kind and r["rms"] == amp
                     and subset in ("all", r["star"])]
            counts = {k: sum(r[k] for r in found)
                      for k in ("eligible", "selected", "recovered", "unrelated_pass")}
            totals.append(dict(star=subset, model=kind, rms=amp, trials=len(found), **counts))
    save(HERE / "sensitivity.csv", totals)


if __name__ == "__main__":
    run()
