"""Calibrate nonlinear waveform scores on measured, previously studied backgrounds."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))
from archive import read, save
from inject import signal, tent
from pairs import LAGS, NT, choose, normalize, scan_scores, scores, validate
from shape import fold

TRAIN = ("tent", "copied_noise", "scrambled")
OTHER = ("inverted", "exponential", "shots")
BASIC = ("fold", "inverse", "skew", "lag2", "averaged")
METHODS = BASIC + ("joint",)
FIXED = ("fold", "inverse")
PILOT = (("tent", 1.), ("copied_noise", 1.))
EXTENDED = tuple((k, 1.) for k in TRAIN + OTHER) + (("tent", .5), ("tent", 2.))
RESOURCES = ("protocol.md", "receiver.py", "../shape.py", "../pairs.py", "../inject.py",
             "../validation.csv", "../extension/validation.csv", "../archive.csv",
             "../extension/archive.csv", "../intervals/discovery.csv", "../intervals/later.csv")


def digest():
    return {f: hashlib.sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in RESOURCES}


def stars(path):
    selected = {r["star"] for r in read(path / "validation.csv")
                if r["mode"] == "quantized" and int(r["eligible"]) >= 120}
    rows = read(path / "archive.csv")
    checks = {r["key"]: r["reduction_sha256"] for f in ("discovery.csv", "later.csv")
              for r in read(BASE / "intervals" / f)}
    for j in range(0, len(rows), 6):
        group = rows[j:j+6]
        star = group[0]["source"]
        if star not in selected:
            continue
        data = []
        for r in group:
            with np.load(path / "scratch" / (r["key"] + "_reduced.npz"), allow_pickle=False) as d:
                x = d["x"]
                if hashlib.sha256(x.tobytes()).hexdigest() != checks[r["key"]]:
                    raise ValueError("Changed reduction " + r["key"])
                data.append(x)
        x = np.stack(data)
        yield star, x, scan_scores(scores(x).swapaxes(0, 1))


def waveform(lag, seed, kind):
    if kind in ("tent", "copied_noise"):
        return signal(12, lag, seed, kind)
    if kind == "inverted":
        return -signal(12, lag, seed, "tent")
    rng = np.random.default_rng(seed)
    phase = rng.integers(2*lag, size=(12, 1))
    size = NT//2 + 2*lag
    if kind == "scrambled":
        ref = tent(12, size, rng)
        ft = np.fft.rfft(ref)
        ft[:, 1:-1] *= np.exp(2j*np.pi*rng.random(ft[:, 1:-1].shape))
        ref = np.fft.irfft(ft, n=size)
    elif kind == "exponential":
        ref = -rng.exponential(size=(12, size))
    elif kind == "shots":
        u = -(rng.random((12, size+3)) < 1/12).astype(float)
        ref = sum(.5**k * u[:, 3-k:3-k+size] for k in range(4))
    else:
        raise ValueError(kind)
    t = np.arange(NT)[None, :] + phase
    index = (t // (2*lag))*lag + t % lag
    return normalize(np.take_along_axis(ref, index, axis=1))


def inject(x, lag, seed, kind, amp):
    wave = waveform(lag, seed, kind).reshape(x[::2].shape)
    mixed = wave.copy()
    mixed[..., :-1] = (wave[..., :-1] + wave[..., 1:])/2
    y = x.copy()
    y[::2] = normalize(x[::2] + amp*mixed)
    return y


def first_gate(y, original, tile, idx):
    mat = original.copy()
    mat[::2, tile] = scan_scores(scores(y[::2]).swapaxes(0, 1))
    p = mat.reshape(3, 2, 32, 4)
    best = choose(p[:1])
    return int(best == (tile, idx) and validate(p[1:], best)["outcome"] == "pass")


def inverse(x):
    h = (1 + np.exp(2j*np.pi*np.fft.rfftfreq(x.shape[-1])))/2
    w = h.conj()/(np.abs(h)**2 + .25)
    return normalize(np.fft.irfft(np.fft.rfft(x)*w, n=x.shape[-1]))


def aligned(x, lag):
    """Estimate a phase from correlation only, leaving room for a partial end frame."""
    m = NT // (2*lag) - 1
    n = 2*lag*m
    product = x[:, :n] * x[:, lag:lag+n]
    profile = product.reshape(len(x), m, 2*lag).sum(1)
    circular = np.concatenate((profile, profile), axis=1)
    sums = np.lib.stride_tricks.sliding_window_view(circular, lag, axis=1).sum(-1)
    start = np.argmax(sums[:, :2*lag], axis=1)
    frames = np.take_along_axis(x, start[:, None] + np.arange(n), axis=1)
    avg = frames.reshape(len(x), m, 2, lag).mean(axis=2)
    return normalize(avg.reshape(len(x), -1)).reshape(avg.shape)


def moments(x):
    """x has shape (window, block, time). Never join the ends of two blocks."""
    stats = [-np.mean(x**3, axis=(1, 2))]
    for d in (1, 2, 3):
        a, b = x[..., :-d], x[..., d:]
        stats.extend([-np.mean(a*a*b, axis=(1, 2)), -np.mean(a*b*b, axis=(1, 2))])
    return np.stack(stats, axis=1)


def features(x, lag):
    z = x.reshape(-1, NT)
    plain, avg = moments(z[:, None, :]), moments(aligned(z, lag))
    basic = np.stack((fold(z), fold(inverse(z)), plain[:, 0],
                      plain[:, 3] - plain[:, 4], avg[:, 3] - avg[:, 4]), axis=1)
    a = np.column_stack((basic, plain, avg)).reshape(*x.shape[:2], -1)
    return scan_scores(a.swapaxes(0, 1))


def collect(path, run, seed, cases):
    rows = []
    for star, background, original in stars(path):
        for tile in range(32):
            idx = tile % 4
            lag = LAGS[idx]
            key = [seed, int(star[3:]), tile]
            x = background[:, :, tile, :]
            off = features(x[3::2], lag)
            for kind, amp in cases:
                y = inject(x, lag, key, kind, amp)
                f = np.stack((features(y[2::2], lag), off))
                if not np.isfinite(f).all():
                    raise ValueError((star, tile, "missing window medians"))
                row = dict(sample=run, star=star, tile=tile, lag=lag, model=kind, rms=amp,
                           pair=first_gate(y, original, tile, idx))
                rows.append((row, f))
        print(run, star, flush=True)
    return rows


def cut(v, w, labels):
    vals = np.unique(v)
    mids = (vals[1:] + vals[:-1])/2
    correct = ((v[:, None] >= mids) == labels[:, None])
    # Each group has integer total weight to break ties reproducibly.
    quality = np.sum(correct * w[:, None], axis=0)
    return float(mids[np.flatnonzero(quality == quality.max())[-1]])


def inputs(rows):
    return np.stack([r[1] for r in rows])


def transforms(z, model):
    joint = (z[..., len(BASIC):] - model["center"]) / model["std"] @ model["weight"]
    return np.concatenate((z[..., :len(BASIC)], (joint + model["intercept"])[..., None]), axis=-1)


def fit(rows):
    z = inputs(rows)
    y = np.array([row["model"] == "tent" for row, _ in rows])
    x = z[:, 0, :, len(BASIC):].reshape(-1, 14)
    cls = np.repeat(y, 2)
    w = np.where(cls, 2., 1.)
    w /= w.sum()
    center = w @ x
    std = np.sqrt(w @ (x-center)**2)
    a = (x-center)/std
    b = np.where(cls, 1., -1.)
    beta = np.linalg.solve((a.T*w) @ a + .25*np.eye(14), a.T @ (w*b))
    model = dict(center=center.tolist(), std=std.tolist(), weight=beta.tolist(),
                 intercept=float(w @ (b-a@beta)), hashes=digest())
    stats = transforms(z, model)
    v = np.concatenate((stats[y, 0].reshape(-1, 6), stats[~y, 0].reshape(-1, 6),
                        stats[y, 1].reshape(-1, 6)))
    n = 2*int(y.sum())
    weights = np.repeat([2, 1, 2], [n, 2*n, n])
    labels = np.arange(4*n) < n
    model["cut"] = {name: cut(v[:, j], weights, labels) for j, name in enumerate(METHODS)}
    return model


def outcomes(rows, model):
    results = []
    stats = transforms(inputs(rows), model)
    for (row, _), v in zip(rows, stats, strict=True):
        result = dict(row)
        for j, name in enumerate(METHODS):
            on, off = float(v[0, : ,j].min()), float(v[1, :, j].max())
            result[name + "_on"] = format(on, ".10g")
            result[name + "_off"] = format(off, ".10g")
            result[name] = int(on >= model["cut"][name] > off)
            if name in FIXED:
                result[name + "_fixed"] = int(on >= .10 > off)
        results.append(result)
    return results


def totals(rows):
    grouped = {}
    for r in rows:
        key = r["sample"], r["model"], r["rms"]
        grouped.setdefault(key, []).append(r)
    for (sample, model, amp), data in grouped.items():
        for key in ("fold_fixed", "inverse_fixed", *METHODS):
            yield dict(sample=sample, model=model, rms=amp, receiver=key, trials=len(data),
                       pair=sum(r["pair"] for r in data), shape=sum(r[key] for r in data),
                       both=sum(r[key] * r["pair"] for r in data))


def run(stage):
    path = HERE / "model.json"
    if stage == "train":
        rows = collect(BASE, "training", 517421, [(k, 1.) for k in TRAIN])
        model = fit(rows)
        if path.exists() and json.loads(path.read_text())["hashes"] != digest():
            raise ValueError("Frozen sources changed")
        path.write_text(json.dumps(model, indent=2) + "\n", encoding="utf-8")
        results = outcomes(rows, model)
        save(HERE / "training.csv", results)
    else:
        model = json.loads(path.read_text())
        if model["hashes"] != digest():
            raise ValueError("Changed inputs or estimator")
        legacy = collect(BASE, "original", 71053, PILOT)
        extension = collect(BASE / "extension", "extension", 981203, EXTENDED)
        results = outcomes(legacy + extension, model)
        save(HERE / "trials.csv", results)
    summary = list(totals(results))
    save(HERE / (stage + "_counts.csv"), summary)
    for r in summary:
        if r["model"] == "tent" and r["rms"] == 1.:
            print(r)


if __name__ == "__main__":
    if sys.argv[1:] not in (["train"], ["test"]):
        raise SystemExit("Run receiver.py train, then receiver.py test")
    run(sys.argv[1])
