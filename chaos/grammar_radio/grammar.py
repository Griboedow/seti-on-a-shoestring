"""Learn a context table on one scan. Compare log loss on new windows."""
import numpy as np

WIDTHS = (1, 2, 3, 4, 6, 8, 12)
DEPTHS = {2: (2, 3, 4), 3: (2, 3, 4), 4: (2, 3)}
RATE = .02
DRAWS = 19


def valid(pair):
    return [s[np.isfinite(s).all(axis=1)] for s in pair]


def bins(x, w):
    if w == 1:
        return x
    # Compare offsets on equal counts. Discard up to one extra last complete bin.
    n = (x.shape[1]-w+1)//w
    t = np.pad(x.cumsum(axis=1), ((0, 0), (1, 0)))
    z = ((t[:, w:]-t[:, :-w])[:, :n*w]/w).reshape(len(x), n, w)
    offset = np.sum(np.diff(z, axis=1)**2, axis=1).argmax(axis=1)
    return z[np.arange(len(x)), :, offset]


def alphabet(z, k):
    boundaries = np.quantile(z, np.arange(1, k)/k, axis=1).T
    return (z[:, :, None] > boundaries[:, None]).sum(axis=2)


def hist(c, n):
    offset = np.arange(len(c))[:, None]*n
    return np.bincount((c+offset).ravel(), minlength=len(c)*n).reshape(len(c), -1)


def contexts(s, h, k):
    t = s.shape[1]-h
    prev = s[:, h-1:-1]
    y = s[:, h:]
    index = np.zeros_like(y)
    same = np.ones_like(y, bool)
    duration = np.zeros_like(y)
    for i in range(h):
        index = k*index+s[:, i:i+t]
        if i:
            same &= prev == s[:, h-1-i:h-1-i+t]
            duration += same
    counts = hist(index*k+y, k**(h+1))
    first = hist(prev*k+y, k*k)
    runs = hist((prev*h+duration)*k+y, k*h*k)
    return counts, first, runs


def model(counts, w, k, h):
    n = counts[:2].sum(axis=0).reshape(-1, k)
    return dict(width=w, alphabet=k, depth=h, counts=n.tolist())


def table(fit):
    a = np.array(fit["counts"], dtype=float)+.5
    return np.log2(a/a.sum(axis=1, keepdims=True)).ravel()


def mle(a, k):
    x = a.reshape(len(a), -1, k)
    n = x.sum(axis=2)
    return (a*np.log2(np.maximum(1, a))).sum(1)-(n*np.log2(np.maximum(1, n))).sum(1)


def gains(counts, first, runs, fit):
    score = counts @ table(fit)
    k = fit["alphabet"]
    return np.stack((score-mle(first, k), score-mle(runs, k), first.sum(axis=1)), axis=-1)


def aggregate(values, cut):
    on, off = values[:cut].sum(axis=0), values[cut:].sum(axis=0)
    return dict(first=float(on[0]/on[2]), rate=float(on[1]/on[2]), bits=float(on[1]),
                terms=int(on[2]), control=float(off[1]/off[2]),
                margin=float(on[1]/on[2]-max(0., off[1]/off[2])))


def discover(pair):
    a, b = valid(pair)
    if min(len(a), len(b)) < 3:
        return None, None
    x = np.concatenate((a, b))
    best = None
    for w in WIDTHS:
        z = bins(x, w)
        for k, depths in DEPTHS.items():
            s = alphabet(z, k)
            for h in depths:
                counts, first, runs = contexts(s, h, k)
                fit = model(counts, w, k, h)
                values = gains(counts[2:], first[2:], runs[2:], fit)
                trial = aggregate(values, len(a)-2)
                if best is None or trial["margin"] > best["margin"]:
                    best, chosen = trial, fit
    return chosen, best


def symbols(x, fit):
    return alphabet(bins(x, fit["width"]), fit["alphabet"])


def scores(s, fit):
    return gains(*contexts(s, fit["depth"], fit["alphabet"]), fit)


def later(pair, fit):
    a, b = valid(pair)
    if min(len(a), len(b)) < 3 or fit is None:
        return None
    s = symbols(np.concatenate((a, b)), fit)
    return aggregate(scores(s, fit), len(a))


def shuffle(s, rng, k):
    """Shuffle complete return excursions. Keep endpoints and all adjacent counts."""
    x = s.copy()
    for symbol in rng.permutation(k):
        ids = np.flatnonzero(x == symbol)
        if len(ids) < 3:
            continue
        left = ids[:-1]
        lengths = np.diff(ids)
        order = rng.permutation(len(left))
        sizes = lengths[order]
        starts = np.cumsum(sizes)-sizes
        indices = np.arange(sizes.sum())+np.repeat(left[order]-starts, sizes)
        x[ids[0]:ids[-1]] = x[indices]
    return x


def diagnostics(scan, fit, seed):
    x = scan[np.isfinite(scan).all(axis=1)]
    s = symbols(x, fit)
    rng = np.random.default_rng(seed)
    spec = np.fft.rfft(x, axis=1)
    draws = np.broadcast_to(spec, (DRAWS, *spec.shape)).copy()
    phase = rng.uniform(-np.pi, np.pi, size=draws[:, :, 1:-1].shape)
    draws[:, :, 1:-1] *= np.exp(1j*phase)
    copies = np.fft.irfft(draws, axis=-1).reshape(-1, x.shape[1])
    fourier = symbols(copies, fit)
    paired = np.array([shuffle(y, rng, fit["alphabet"]) for _ in range(DRAWS) for y in s])
    result = {}
    actual = scores(s, fit)[:, 1].sum()
    for tag, ref in [("spectrum", fourier), ("pairs", paired)]:
        trials = scores(ref, fit)[:, 1].reshape(DRAWS, len(s)).sum(axis=1)
        result[tag+"_max"] = float(trials.max())
        result[tag+"_ge"] = int(np.sum(trials >= actual-1e-10))
    return result


def decide(s):
    if any(v is None for v in s):
        return dict(usable=0, preliminary=0, weakest="")
    weakest = min(r["margin"] for r in s)
    ok = weakest >= RATE and min(r["bits"] for r in s[1:]) >= 20
    return dict(usable=1, preliminary=int(ok), weakest=weakest)


def final(row):
    return int(row["preliminary"] and not any(int(row[j+"_"+tag+"_ge"])
               for j in ("b", "c") for tag in ("spectrum", "pairs")))
