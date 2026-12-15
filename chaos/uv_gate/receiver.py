"""One selected, integrated tick per frame. No clean reference in a word."""
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view as windows

WIDTHS = (1, 2, 3, 4, 6, 8, 12)
ALT = np.array([[0, 3, 4, 7, 8, 11], [1, 2, 5, 6, 9, 10]])
CONST = np.array([np.arange(0, 12, 2), np.arange(1, 12, 2)])
REPS = 64


def valid(m):
    return (np.isfinite(m[1:3]) & (m[1:3] > 0)).all(axis=0)


def starts(m, w):
    return np.flatnonzero(windows(valid(m), 12*w).all(axis=-1))


def integrate(x, at, w):
    sums = windows(x, w, axis=-1).sum(axis=-1)
    return sums[..., at[:, None]+w*np.arange(12)]


def energy(pair):
    # Leading axes hold independent replays or starts. Last two are word and frame.
    d = np.diff(np.log(pair), axis=-1)**2
    vote = np.sign(d[..., ::2].mean(-1)-d[..., 1::2].mean(-1))
    return .5+.25*(vote[..., 0]-vote[..., 1])


def shape(pair):
    y = np.log(pair)
    return (y-y[..., 2:3])[..., [0, 1, 3, 4, 5]]


def train(series, w):
    x = np.concatenate([integrate(m[1], starts(m, w), w) for _, m in series])
    pair = x[:, ALT]
    z = shape(pair)
    mu = z.mean(0)
    cov = np.stack([np.cov(v.T) for v in z.transpose(1, 0, 2)])
    ridge = .03*np.trace(cov, axis1=1, axis2=2)/5+1e-12
    cov += ridge[:, None, None]*np.eye(5)
    return mu, np.linalg.inv(cov), np.linalg.slogdet(cov)[1], pair.sum(-1).mean(0)


def classify(pair, model):
    mu, inv, logdet, total = model
    q = shape(pair)[:, :, None, :]-mu
    metric = np.einsum("rwci,cij,rwcj->rwc", q, inv, q)+logdet
    distance = abs(pair.sum(-1)[:, :, None]-total)

    def correct(cost):
        v = np.sign(cost[:, :, 1]-cost[:, :, 0])
        return .5+.25*(v[:, 0]-v[:, 1]).mean()
    return correct(metric), correct(distance)


def structure(m, w, lag):
    ok = windows(valid(m), (lag+1)*w).all(-1)
    i = np.flatnonzero(ok)[:, None]+np.array([0, lag*w])
    signal = windows(m[1], w).sum(-1)[i]
    var = windows(m[2]**2, w).sum(-1)[i]
    return np.mean(np.diff(np.log(signal), axis=1)**2), np.mean((var/signal**2).sum(1))


def noise(exp, m):
    rng = np.random.default_rng(417000+exp)
    ok = valid(m)
    rate, err = np.where(ok, m[1:3], 0.)
    sky_ok = np.isfinite(m[3]).all() and (m[3] >= 0).all()
    sky = m[3] if sky_ok else np.zeros_like(rate)
    size = (REPS, len(rate))
    perturbed = rate+err*rng.standard_normal(size)
    shot = rng.poisson(rate, size=size)
    ambient = rng.poisson(sky, size=size)
    read = rng.normal(0., 3., size=size)
    shuffled, phase = np.zeros(size), np.zeros(size)
    endpoints = np.flatnonzero(np.diff(np.r_[False, ok, False])).reshape(-1, 2)
    for i, j in endpoints:
        shuffled[:, i:j] = np.stack([rng.permutation(rate[i:j]) for _ in range(REPS)])
    for i, j in endpoints:
        z = np.fft.rfft(np.log(rate[i:j]))
        angle = rng.uniform(-np.pi, np.pi, (REPS, len(z)))
        angle[:, 0] = 0.
        if (j-i) % 2 == 0:
            angle[:, -1] = 0.
        phase[:, i:j] = np.exp(np.fft.irfft(z*np.exp(1j*angle), n=j-i))
    return sky_ok, sky, perturbed, shot, ambient, read, shuffled, phase


def trial(m, w, model, draws):
    at = starts(m, w)
    x = integrate(m[1], at, w)
    a = energy(x[:, ALT])
    aligned = at % (12*w) == 0
    d1, n1 = structure(m, w, 1)
    d3, _ = structure(m, w, 3)
    normal, total = classify(x[:, ALT], model)
    sky_ok, sky, perturbed, shot, ambient, read, shuffled, phase = draws
    b = integrate(sky, at, w)
    paired = b[:, ::2]+b[:, 1::2]
    bg = energy(np.maximum(.5, b[:, ALT])).mean() if sky_ok else np.nan
    plus = energy(x[:, ALT]+paired[:, None, :]).mean() if sky_ok else np.nan
    both = (x[:, ::2]+x[:, 1::2])*.5
    zero = energy(np.stack([both, both], axis=1)).mean()
    measures = dict(possible=len(m[0])-12*w+1, starts=len(at), disjoint=aligned.sum(),
                    energy=a.mean(), aligned=a[aligned].mean() if aligned.any() else np.nan,
                    constant=energy(x[:, CONST]).mean(), zero=zero, gaussian=normal, total=total,
                    background=bg, with_sky=plus, D1=d1, D3=d3, noise1=n1)
    counts = integrate(shot, at, w)[..., ALT]
    sky_counts = integrate(ambient, at, w)
    detector = sky_counts[..., ::2]+sky_counts[..., 1::2]+read[:, at[:, None]+np.arange(6)*2*w]
    sims = {"count_read": energy(np.maximum(.5, counts+detector[:, :, None, :])).mean(axis=1)}
    for label, series in [("extra_error", perturbed), ("shuffle", shuffled), ("phase", phase)]:
        pair = integrate(series, at, w)[..., ALT]
        if label == "extra_error":
            pair = np.maximum(.5, pair)
        sims[label] = energy(pair).mean(axis=1)
    return measures, sims

