"""FFT of the powered first product and an unrefitted moving-axis forecast."""
import json
import sys
import numpy as np
from archive import HERE, pin
from windows import FIRST, FROZEN, record, valid

TAU = 2*np.pi
ORDERS = np.arange(2, 17)
FFT = 8192
METHODS = ("moving", "stationary", "reverse")


def groups(data, ids, method):
    """Preserve all scheduled indices, reversing within sections only for a control."""
    src = data["A"]["ids"]
    at = np.searchsorted(src, ids)
    assert np.array_equal(src[at], ids)
    sl = slice(None, None, -1) if method == "reverse" else slice(None)
    return [(v["field"][at][:, sl], valid(v["info"])[sl]) for v in data.values()]


def derated_peak(u, good, moving):
    # Axes position, order, time. Keep zero-weight holes at their true spin indices.
    d = u[..., :-1]**2*u[..., 1:].conj()
    d *= good[1:] & good[:-1]
    if moving:
        spec = np.fft.fft(d, n=FFT, axis=-1)
        peak = np.argmax(abs(spec), axis=-1)
        val = np.take_along_axis(spec, peak[..., None], axis=-1)[..., 0]
    else:
        peak = np.zeros(d.shape[:2], dtype=int)
        val = d.sum(axis=-1)
    w = TAU*peak/FFT
    return peak, np.angle(val*np.exp(1j*w))


def raw_veto(theta, w, n):
    # Derotating the raw angle has m possible slope conventions. Test all of them.
    out = []
    for j, m in enumerate(ORDERS):
        y = np.exp(1j*(theta-w[:, j, None]*n/m))
        alias = np.exp(-1j*TAU*(np.arange(m)[:, None]*n % m)/m)
        sums = np.einsum("it,kt->ik", y, alias, optimize=False)
        out.append(abs(sums).max(axis=1)/len(n))
    return np.stack(out, axis=1)


def compute(samples, moving):
    result = []
    index = 0
    for block, (x, good) in enumerate(samples):
        x = x.astype(complex, copy=False)
        n = index+np.arange(x.shape[1])
        index += len(n)
        assert x.shape[2] == 3 and np.isfinite(x).all()
        amp = (abs(x[:, good])**2).mean(axis=1)
        ratio = amp[:, 0]/np.maximum(amp[:, 1:].mean(axis=1), 1e-30)
        theta = np.angle(x.transpose(0, 2, 1))
        z = np.exp(1j*theta[:, :, None, :]*ORDERS[None, None, :, None])
        if block == 0:
            peak, phi = derated_peak(z[:, 0], good, moving)
            w = TAU*peak/FFT
        # Removing the motion first applies omega*(n-1) and omega*(3*n-2)
        # to the two products, with absolute n throughout B and C.
        z *= np.exp(-1j*w[:, None, :, None]*n)
        fitted = []
        for h in (1, 2):
            use = good[:-h] & good[h:]
            if h == 2:
                use &= good[1:-1]
            product = z[..., :-h]**(2**h)*z[..., h:].conj()
            value = product[..., use].mean(axis=-1)
            p = (value[:, 0]*np.exp(-1j*(2**h-1)*phi)).real
            fitted.extend((p, abs(value[:, 1]), abs(value[:, 2])))
        a, off_a, blank_a, b, off_b, blank_b = fitted
        y = z[:, 0, :, :][:, :, good]
        width = np.maximum.reduce([abs((y**k).mean(axis=2)) for k in (1, 2, 4)])
        raw = raw_veto(theta[:, 0, :][:, good], w, n[good])
        defined = (x[:, good] != 0).all(axis=(1, 2))[:, None]
        projections = (a >= .35) & (b >= .18)
        contrast = (a >= np.maximum(off_a, blank_a)+.15) & (b >= np.maximum(off_b, blank_b)+.15)
        spread = (width <= .25) & (raw <= .40)
        power = np.broadcast_to(ratio[:, None], a.shape)
        ok = (power >= 1.30) & projections & contrast & spread & defined
        result.append(dict(ratio=power, a=a, b=b, off_a=off_a, blank_a=blank_a,
                           off_b=off_b, blank_b=blank_b, width=width, raw=raw,
                           projections=projections, contrast=contrast, spread=spread, ok=ok))
    out = {k:np.stack([r[k] for r in result], axis=1) for k in result[0]}
    first = out["ok"][:, 0]
    pick = np.where(first.any(axis=1), first.argmax(axis=1)+2, 0)
    score = np.where(pick > 0, out["a"][np.arange(len(pick)), 0, pick-2], -np.inf)
    return dict(**out, peak=peak, phi=phi, pick=pick, score=score)


def scan(samples, moving=True):
    results = []
    for i in range(0, len(samples[0][0]), 24):
        results.append(compute([(x[i:i+24], good) for x, good in samples], moving))
    return {k:np.concatenate([r[k] for r in results]) for k in results[0]}


def ranked(r, bins):
    order = np.lexsort((bins, -r["score"]))
    return order[r["pick"][order] > 0]


def forecast(r, bins):
    def item(i, h):
        return dict(position=int(bins[i]), order=int(ORDERS[h]), peak=int(r["peak"][i, h]),
                    phi=float(r["phi"][i, h]), a=float(r["a"][i, 0, h]))
    winner = ranked(r, bins)
    diag = np.unravel_index(r["a"][:, 0].argmax(), r["a"][:, 0].shape)
    return dict(eligible=[item(i, r["pick"][i]-2) for i in winner],
                diagnostic=item(*diag))


def run(data):
    ids = data["A"]["tested"]
    return {m:scan(groups(data, ids, m), m != "stationary") for m in METHODS}


def freeze():
    pin("first.json", FIRST, True)
    a = record("A", fetch=True)
    stats = run({"A":a})
    f = {m:forecast(r, a["tested"]) for m, r in stats.items()}
    dst = HERE/"forecast.json"
    if not dst.exists():
        dst.write_bytes((json.dumps(f, indent=2)+"\n").encode())
    assert json.loads(dst.read_text()) == f
    pin("forecast_lock.json", FROZEN, True)
    print("Gates measured on A", len(a["tested"]), "tested positions", flush=True)
    print(f, flush=True)


if __name__ == "__main__":
    freeze()
    if sys.argv[1:] == ["--later"]:
        for v in "BC":
            record(v, fetch=True)
            print(v, "saved", flush=True)
