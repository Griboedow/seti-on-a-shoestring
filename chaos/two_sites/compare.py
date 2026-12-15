"""Fixed 64 microsecond references and displaced-clock controls for one burst."""
import math

import numpy as np
import pandas as pd

from reduction import HERE, N_OFF, W_OFF, profiles

START, STEP, GROUP, N = 21000//16, 16, 4, 250
TICKS = START + np.arange(N*GROUP)
FILTERS = {"curvature": np.array([1., -1., -1., 1.]),
           "endpoints": np.array([-1., 0., 0., 1.])}


def average(x, begin, n):
    assert begin >= 0 and begin + STEP*n <= len(x)
    return x[begin:begin + STEP*n].reshape(n, STEP).mean(axis=1)


def register(series):
    a, b = series["low"], series["wb"]
    anchor = START + int(np.argmax(a[TICKS]))
    peak = 64000 + int(np.argmax(np.convolve(b[64000:120000], np.ones(STEP), "valid")))
    lag = peak - anchor*STEP + np.arange(-32, 33)
    target = a[anchor-16:anchor+17]
    scores = [np.corrcoef(target, average(b, (anchor-16)*STEP + d, 33))[0,1] for d in lag]
    best = int(np.argmax(scores))
    use = (np.abs(TICKS - anchor) > 32).reshape(N, GROUP).all(axis=1)
    return int(lag[best]), use, pd.DataFrame(dict(anchor=anchor, peak=peak, lag=lag,
                                                 rho=scores, chosen=lag == lag[best]))


def scale(series, weights, wb=False):
    vals = []
    step = STEP if wb else 1
    for a, b in W_OFF if wb else N_OFF:
        n = (b-a)//(step*GROUP)
        x = series[a:a+n*GROUP*step].reshape(n, GROUP, step).mean(axis=-1)
        vals.append(x @ weights)
    sd = np.concatenate(vals).std()
    assert np.isfinite(sd) and sd > 0
    return sd


def signed(x):
    return np.where(x < 0, -1, 1)


def category(u, v, use, mode):
    a = use & (np.abs(u) >= 5 if mode in ("nrt", "both") else True)
    b = use & (np.abs(v) >= 5 if mode in ("wb", "both") else True)
    return a, b


def fraction(m, n):
    return m / n if n else np.nan


def score(u, v, use, mode):
    a, b = category(u, v, use, mode)
    x, y = signed(u), signed(v)
    keep = a & b
    n = int(keep.sum())
    same = keep & (x == y)
    k = int(same.sum())
    minority = min(int((z[keep] == s).sum()) for z in (x, y) for s in (-1, 1))
    idx = (np.arange(N)[None,:] - np.arange(1, N)[:,None]) % N
    valid = a[None,:] & b[idx]
    count = valid.sum(axis=1)
    match = (valid & (x[None,:] == y[idx])).sum(axis=1)
    enough = (count > 0) & (2*count >= n)
    ahead = int((enough & (match*n >= k*count)).sum())
    controls = int(enough.sum())
    rank = (1+ahead)/(1+controls) if n else np.nan
    ok = n >= 24 and 5*minority >= n and 5*k >= 4*n and controls >= 100 and rank <= 0.01
    message = np.random.default_rng(5011).choice([-1, 1], size=N)
    decoded = (message * x) * y
    assert np.array_equal(message[keep] == decoded[keep], same[keep])
    return dict(mode=mode, n=n, same=k, agreement=fraction(k,n), minority=minority,
                early_n=int(keep[:N//2].sum()), early_k=int(same[:N//2].sum()),
                late_n=int(keep[N//2:].sum()), late_k=int(same[N//2:].sum()),
                controls=controls, as_good=ahead, rank=rank, passed=bool(ok))


def alignment(u, v, use, passes):
    a, b = category(u, v, use, "both")
    n, m, l = map(lambda z: int(z.sum()), (use, a, b))
    both = int((a & b).sum())
    union = int((a | b).sum())
    same = int((a & b & (signed(u) == signed(v))).sum())
    errors = both-same
    return dict(available=n, nrt=m, wb=l, both=both, same=same,
                nrt_only=m-both, wb_only=l-both, union=union,
                retained=both/n, jaccard=fraction(both,union),
                same_per_union=fraction(same,union), independent=bool(passes and 5*both >= 4*union),
                nrt_mask_bits=math.log2(math.comb(n,m)), wb_mask_bits=math.log2(math.comb(n,l)),
                filler_to_nrt_ber=fraction(errors+0.5*(m-both),m),
                filler_to_wb_ber=fraction(errors+0.5*(l-both),l))


def evaluate(series):
    lag, use, fit = register(series)
    results, masks, slots = [], [], []
    for key in ("low", "high"):
        for name, dt in [("curvature", i) for i in (0,-16,16,-40000)] + [("endpoints", 0)]:
            weights = FILTERS[name]
            b = average(series["wb"], STEP*START+lag+dt, len(TICKS))
            u = series[key][TICKS].reshape(N,GROUP) @ weights / scale(series[key], weights)
            v = b.reshape(N,GROUP) @ weights / scale(series["wb"], weights, True)
            info = dict(band=key, statistic=name, shift_us=dt)
            for mode in ("all", "nrt", "wb", "both"):
                results.append(info | score(u, v, use, mode))
            masks.append(info | alignment(u, v, use, results[-1]["passed"]))
            slots.append(pd.DataFrame(dict(**info, slot=np.arange(N), eligible=use, nrt=u, wb=v)))
    return {"registration":fit, "scores":pd.DataFrame(results), "masks":pd.DataFrame(masks),
            "slots":pd.concat(slots, ignore_index=True)}


def tables(series, create=False):
    out = evaluate(series)
    for name, df in out.items():
        path = HERE/(name+".csv")
        if create and not path.exists():
            df.to_csv(path, index=False, float_format="%.14g", lineterminator="\n")
        pd.testing.assert_frame_equal(df, pd.read_csv(path), check_dtype=False,
                                      check_exact=False, rtol=2.e-8, atol=2.e-8)
    return out


if __name__ == "__main__":
    tab = tables(profiles(), True)
    print(tab["registration"].query("chosen").to_string(index=False))
    for k in ("scores", "masks"):
        print(tab[k].query("shift_us == 0 and statistic == 'curvature'").to_string(index=False))
