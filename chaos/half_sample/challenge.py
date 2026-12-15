"""A second calibration after ordinary asymmetric noise fooled the first classifier."""
import hashlib
import json
import sys

import numpy as np

from receiver import (BASE, BASIC, EXTENDED, HERE, LAGS, NT, OTHER, TRAIN, collect,
                      digest, features, first_gate, inputs, normalize, save, stars, tent,
                      transforms)

MODEL = HERE / "challenge_model.json"
KINDS = TRAIN + OTHER
ADDITIONAL = ("reverse", "gamma", "long_shots")


def hashes():
    return dict(digest(), **{f: hashlib.sha256((HERE / f).read_bytes().replace(
        b"\r\n", b"\n")).hexdigest() for f in ("model.json", "challenge_plan.md", "challenge.py")})


def fit(rows):
    x = inputs(rows)[:, 0, :, len(BASIC):].reshape(-1, 14)
    groups = np.repeat([row["model"] for row, _ in rows], 2)
    means = np.stack([x[groups == k].mean(0) for k in KINDS])
    residuals = np.concatenate([x[groups == k] - mean for k, mean in zip(KINDS, means, strict=True)])
    cov = residuals.T @ residuals / (len(x) - len(KINDS))
    precision = np.linalg.inv(cov + .25*np.diag(np.diag(cov)))
    return dict(hashes=hashes(), classes=list(KINDS), means=means.tolist(),
                precision=precision.tolist())


def extra_waveform(lag, seed, kind):
    rng = np.random.default_rng(seed)
    phase = rng.integers(2 * lag, size=(12, 1))
    size = NT//2 + 2*lag
    if kind == "reverse":
        ref = tent(12, size, rng)[:, ::-1]
    elif kind == "gamma":
        ref = -rng.gamma(4, size=(12, size))
    elif kind == "long_shots":
        u = -(rng.random((12, size+7)) < 1/6).astype(float)
        ref = sum(.75**k * u[:, 7-k:7-k+size] for k in range(8))
    else:
        raise ValueError(kind)
    t = np.arange(NT)[None, :] + phase
    index = (t//(2*lag))*lag + t % lag
    return normalize(np.take_along_axis(ref, index, axis=1))


def extra_trials(seed):
    for star, background, original in stars(BASE / "extension"):
        for tile in range(32):
            idx = tile % 4
            lag = LAGS[idx]
            key = [seed, int(star[3:]), tile]
            x = background[:, :, tile, :]
            off = features(x[3::2], lag)
            for kind in ADDITIONAL:
                y = x.copy()
                wave = extra_waveform(lag, key, kind).reshape(y[::2].shape)
                wave[..., :-1] = (wave[..., :-1] + wave[..., 1:])/2
                y[::2] = normalize(x[::2] + wave)
                f = np.stack((features(y[2::2], lag), off))
                yield dict(sample="extension", star=star, tile=tile, lag=lag, model=kind,
                           rms=1., pair=first_gate(y, original, tile, idx)), f


def advantages(z, model):
    diff = z[..., None, len(BASIC):] - np.array(model["means"])
    dist = np.sum((diff @ np.array(model["precision"])) * diff, axis=-1)
    return dist[..., 1:].min(-1) - dist[..., 0]


def run(stage):
    if stage == "train":
        data = []
        for seed in (667103, 815728):
            data.extend(collect(BASE, "training", seed, [(k, 1.) for k in KINDS]))
        model = fit(data)
        if MODEL.exists() and json.loads(MODEL.read_text())["hashes"] != hashes():
            raise ValueError("Frozen sources changed")
        MODEL.write_text(json.dumps(model, indent=2) + "\n", encoding="utf-8")
        return
    model = json.loads(MODEL.read_text())
    old = json.loads((HERE / "model.json").read_text())
    if model["hashes"] != hashes() or old["hashes"] != digest():
        raise ValueError("Frozen sources changed")
    rows = collect(BASE / "extension", "extension", 296703, EXTENDED)
    rows.extend(extra_trials(296703))
    z = inputs(rows)
    baseline = transforms(z, old)[..., -1] - old["cut"]["joint"]
    new = advantages(z, model)
    results, grouped = [], {}
    for (row, _), v, u in zip(rows, baseline, new, strict=True):
        result = dict(row, baseline=int(v[0].min() >= 0 > v[1].max()),
                      challenge=int(u[0].min() > 0 >= u[1].max()),
                      min_target=format(u[0].min(), ".10g"), max_control=format(u[1].max(), ".10g"))
        results.append(result)
        grouped.setdefault((row["model"], row["rms"]), []).append(result)
    summary = []
    for (kind, amp), data in grouped.items():
        line = dict(model=kind, rms=amp, trials=len(data), pair=sum(r["pair"] for r in data))
        for key in ("baseline", "challenge"):
            line[key + "_shape"] = sum(r[key] for r in data)
            line[key + "_both"] = sum(r[key] * r["pair"] for r in data)
        summary.append(line)
    save(HERE / "challenge_trials.csv", results)
    save(HERE / "challenge_counts.csv", summary)


if __name__ == "__main__":
    if sys.argv[1:] not in (["train"], ["test"]):
        raise SystemExit("Run challenge.py train, then challenge.py test")
    run(sys.argv[1])
