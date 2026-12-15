"""Blind intensity acquisition and transfer of a magnitude predictor and parity."""
import numpy as np

N = 2048
NFFT = 8*N
# Three-sample differences between centres i+.5 and i+3.5 have midpoint i+2.
T = np.arange(2, N-1)
TOL = .003


def usable(x):
    return x[np.isfinite(x).all(axis=1)]


def changes(x):
    z = (x[:, 3:]-x[:, :-3])**2
    z = np.minimum(z, np.quantile(z, .99, axis=1, keepdims=True))
    z -= z.mean(axis=1, keepdims=True)
    return z/np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-14)


def peak(z):
    p = (np.abs(np.fft.rfft(z, n=NFFT))**2).mean(axis=0)
    lo, hi = NFFT//16, NFFT//6
    i = lo + int(p[lo:hi+1].argmax())
    a, b, c = p[i-1:i+2]
    d = a-2*b+c
    shift = np.clip((a-c)/(2*d), -.5, .5) if d < 0 else 0
    return float(np.clip((i+shift)/NFFT, 1/16, 1/6))


def acquire(on, off):
    a, b = usable(on), usable(off)
    if min(len(a), len(b)) < 3:
        return None
    z = changes(a)
    f = peak(z)
    h = np.exp((-2j*np.pi*f)*T)
    c = z @ h
    power = float(np.mean(abs(c)**2))
    control = float(np.mean(abs(changes(b) @ h)**2))
    windows = []
    for x, phase in zip(a, (-np.angle(c)/(2*np.pi)) % 1, strict=True):
        edges = (np.arange(int(N*f-phase)+1) + phase)/f
        lo, hi = np.ceil(edges[:-1]).astype(int), np.floor(edges[1:]).astype(int)
        sums = np.r_[0., x.cumsum()]
        u = (sums[hi]-sums[lo])/(hi-lo)
        low, high = np.quantile(u, [.02, .98])
        if high-low <= 1e-12:
            return None
        windows.append((2*u-low-high)/(high-low))
    return dict(period=1/f, power=power, off=control), windows


def features(seq):
    old, now, y = [np.abs(np.concatenate([s[i:len(s)-2+i] for s in seq])) for i in range(3)]
    design = np.column_stack((np.ones(len(y)), old, now))
    return design, np.minimum((10*now).astype(int), 11), y


def coefficients(seq):
    x, j, y = features(seq)
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    table = np.bincount(j, weights=y-x@beta, minlength=12)/(2+np.bincount(j, minlength=12))
    return beta.tolist(), table.tolist()


def gain(seq, model):
    x, j, y = features(seq)
    linear = x@model["beta"]
    fitted = x@np.linalg.lstsq(x, y, rcond=None)[0]
    baseline = min(np.mean((linear-y)**2), np.mean((fitted-y)**2))
    predicted = linear+np.array(model["table"])[j]
    return float((baseline-np.mean((predicted-y)**2))/max(y.var(), 1e-12))


def errors(windows, w, bit):
    loss = []
    for x in windows:
        prefix = np.r_[0, (x > 0).cumsum()]
        parities = (prefix[w:]-prefix[:-w]) % 2
        n = len(parities)
        rates = np.bincount(np.arange(n) % w, weights=parities != bit) / (
            (n+w-1-np.arange(w))//w)
        loss.append(rates.min())
    return float(np.mean(loss))


def model_fit(windows):
    beta, table = coefficients(windows)
    error, w, bit = min((errors(windows, w, bit), w, bit) for w in range(5, 10) for bit in (0, 1))
    return dict(beta=beta, table=table, width=w, bit=bit, train_error=error)


def gate(row, period):
    clock = row["power"] >= 8 and row["power"] > 2*row["off"] and abs(row["period"]/period-1) <= TOL
    law = row["gain"] > .04 and row["gain"]-row["backward"] >= .04
    code = row["error"] <= .10 and .30 <= row["balance"] <= .70
    return dict(clock=int(clock), law=int(law), code=int(code), joint=int(clock and law and code))


def score(timing, seq, model):
    out = dict(**timing, gain=gain(seq, model), backward=gain([s[::-1] for s in seq], model),
               error=errors(seq, model["width"], model["bit"]),
               balance=float(np.mean(np.concatenate(seq)>0)), symbols=sum(map(len, seq)))
    return dict(**out, **gate(out, model["period"]))


def discover(pair):
    result = acquire(*pair)
    if result is None:
        return None, None
    timing, seq = result
    model = dict(period=timing["period"], **model_fit(seq[:2]))
    return model, score(timing, seq[2:], model)


def later(pair, model):
    result = acquire(*pair)
    if result is None:
        return None
    return score(*result, model)


def combine(scores):
    ok = all(s is not None for s in scores)
    return dict(usable=int(ok), **{k: int(ok and all(s[k] for s in scores))
                                  for k in ("clock", "law", "code", "joint")})
