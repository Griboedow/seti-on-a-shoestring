"""Transfer a modulation phase and a categorical X-ray trajectory rule."""
import numpy as np
from scipy.stats import rankdata

N = 1800
FFT = 32768
TAU = 2*np.pi
LIMIT = .025
FIELDS = ("single", "double", "phase", "phase_last", "full")


def wrapped(x):
    return (x+.5) % 1-.5


def scale(x):
    center = np.nanmedian(x, axis=1, keepdims=True)
    sigma = 1.4826*np.nanmedian(np.abs(x-center), axis=1, keepdims=True)
    return (x-center)/sigma


def prepare(x, epoch):
    y = np.clip(scale(x), -5, 5)
    mask = np.isfinite(y).all(axis=0)
    end = np.flatnonzero(mask[2:] & mask[1:-1] & mask[:-2])+2
    valid = mask.sum() >= 900 and len(end) >= 500
    if not epoch:
        valid = valid and (end < 900).sum() >= 200 and (end >= 902).sum() >= 200
    centered = np.where(mask, y - y[:, mask].mean(axis=1, keepdims=True), 0.)
    return {"series": centered, "mask": mask, "end": end, "epoch": epoch,
            "days": int(mask.sum()), "triples": len(end), "usable": bool(valid)}


def pick_frequency(s):
    y = s["series"][[0, 2]]
    cells = np.arange(int(np.ceil(FFT/120)), FFT//3+1)
    f = np.fft.rfft(y, n=FFT, axis=1)[:, cells]
    score = (np.abs(f)**2/(y*y).sum(axis=1, keepdims=True)).min(axis=0)
    return float(cells[np.argmax(score)]/FFT)


def clock(s, f):
    t = np.arange(N)+N*s["epoch"]
    wave = np.exp((-1j*TAU*f)*t)
    y = s["series"][[0, 2]]
    z = y @ wave
    power = np.abs(z)**2/(y*y).sum(axis=1)
    phi, psi = np.angle(z)/TAU
    window = s["mask"]-np.mean(s["mask"])
    w = abs(window @ wave)**2/(window @ window) if np.any(window) else 0.
    return dict(soft=float(phi), lag=float(wrapped(psi-phi)), ps=float(power[0]),
                ph=float(power[1]), window=float(w))


def residuals(s, f):
    mask = s["mask"]
    t = np.arange(N)[mask]
    a = TAU*f*np.outer(t, np.arange(1, 4))
    basis = np.column_stack([np.ones(len(t)), t/N, np.cos(a), np.sin(a)])
    y = s["series"][1, mask]
    err = y-basis @ np.linalg.lstsq(basis, y, rcond=None)[0]
    quantile = np.zeros(N)
    quantile[mask] = (rankdata(err)-.5)/len(t)
    return quantile


def design(s, u, f, reference, k, shift, partition=None):
    end = s["end"]
    if partition == "train":
        end = end[end < 900]
    if partition == "test":
        end = end[end >= 902]
    # A crossing of a gap or the training boundary is never a transition.
    level = np.floor(k*u).astype(int)
    v, w = level[end-2], level[end-1]
    t = end+N*s["epoch"]
    phase = (np.cos(TAU*(t*f+reference+shift)) >= 0).astype(int)
    return [(w, k), (v*k+w, k*k), (phase, 2),
            (phase*k+w, 2*k), ((phase*k+v)*k+w, 2*k*k)], level[end]


def fit(design_data, k):
    X, y = design_data
    result = {}
    for key, (x, n) in zip(FIELDS, X, strict=True):
        counts = .5+np.bincount(k*x+y, minlength=n*k).reshape(n, k)
        result[key] = (counts/counts.sum(axis=1, keepdims=True)).tolist()
    return result


def score(design_data, model):
    X, y = design_data
    scores = {}
    for key, (x, _) in zip(FIELDS, X, strict=True):
        scores[key] = float(np.log2(np.asarray(model[key])[x, y]).mean())
    return dict(gain=scores["full"]-max(scores[k] for k in FIELDS[:-1]),
                memory=scores["double"]-scores["single"], **scores)


def decide(features, metric, reference):
    a = abs(wrapped(features["soft"]-reference["soft"]))
    b = abs(wrapped(features["lag"]-reference["lag"]))
    p = min(features["ps"], features["ph"])
    powers = p >= 15 and p > 3*features["window"]
    stable = a <= .125 and b <= .08
    code = metric["gain"] >= LIMIT
    return dict(**features, **metric, soft_error=a, lag_error=b, powers=int(powers),
                stable=int(stable), clock=int(powers and stable), path=int(code),
                joint=int(powers and stable and code))


def audit(s):
    return {k: int(s[k]) for k in ("days", "triples", "usable")}


def learn(x):
    s = prepare(x, 0)
    if not s["usable"]:
        return audit(s), None
    f = pick_frequency(s)
    ref = clock(s, f)
    u = residuals(s, f)
    variants = []
    for k in (2, 3):
        for shift in (0., .25):
            args = s, u, f, ref["soft"], k, shift
            model = fit(design(*args, "train"), k)
            metric = score(design(*args, "test"), model)
            variants.append((metric["gain"], -k, -shift, metric))
    _, neg_k, neg_offset, metric = max(variants)
    k, offset = -neg_k, -neg_offset
    full = fit(design(s, u, f, ref["soft"], k, offset), k)
    frozen = dict(frequency=f, k=k, offset=offset, reference=ref, tables=full)
    row = dict(**audit(s), period=1/f, k=k, offset=offset, **decide(ref, metric, ref))
    return row, frozen


def validate(x, epoch, frozen):
    s = prepare(x, epoch)
    if not s["usable"] or frozen is None:
        return audit(s)
    f, ref = frozen["frequency"], frozen["reference"]
    features = clock(s, f)
    u = residuals(s, f)
    dataset = design(s, u, f, ref["soft"], frozen["k"], frozen["offset"])
    metric = score(dataset, frozen["tables"])
    return dict(**audit(s), period=1/f, k=frozen["k"], offset=frozen["offset"],
                **decide(features, metric, ref))
