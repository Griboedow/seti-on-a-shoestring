"""Measured-laser benchmark. Generate each ordinary reference without sharing test phases."""
import io
import sys
import requests
from predict import (HERE, SCR, pin, save, np, pd, hashlib, rows, choose, residual, summary,
                     LINEAR, LOCAL, depth)

SOURCE = ("https://raw.githubusercontent.com/reservoirpy/reservoirpy/"
          "692177da5121eee71597159e2abb21a1c6a25d18/reservoirpy/datasets/santafe_laser.npy")
DIGEST = "8c07281200935596f8e28bc94e1bb25e9964ab7d7f63c5e27ac87b810ac3b33a"
LAB = ["design.md", "predict.py", "laser.py"]
N = 39


def source(download=False):
    path = SCR/"laser.npy"
    if not path.exists():
        other = HERE.parent/"return_optical"/"scratch"/"laser.npy"
        if other.exists():
            blob = other.read_bytes()
        elif download:
            response = requests.get(SOURCE, timeout=30)
            response.raise_for_status()
            blob = response.content
        else:
            raise FileNotFoundError(path)
        assert hashlib.sha256(blob).hexdigest() == DIGEST
        if download:
            SCR.mkdir(exist_ok=True)
            path.write_bytes(blob)
    else:
        blob = path.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == DIGEST
    x = np.load(io.BytesIO(blob), allow_pickle=False).ravel().astype(float)+.5
    assert len(x) == 10093 and min(x) > 0
    return np.split(x[:9984], [4096, 5888, 7936])


def randomized(x, rng):
    target = np.sort(x)
    spec = abs(np.fft.rfft(x))
    y = rng.permutation(x)
    for _ in range(50):
        phases = np.angle(np.fft.rfft(y))
        v = np.fft.irfft(spec*np.exp(1j*phases), n=len(x))
        y[np.argsort(v)] = target
    assert np.array_equal(np.sort(y), target)
    diff = np.linalg.norm((abs(np.fft.rfft(y))-spec)[1:])/np.linalg.norm(spec[1:])
    return y, diff


def compare_hosts(sections, sigma, rng, seed, mismatch):
    # Identical added readout error on the laser and each matched control.
    errors = [rng.normal(0, sigma, len(x)) for x in sections]
    observed = [np.log(x)+e for x, e in zip(sections, errors, strict=True)]
    rec, traces = [], {}
    for horizon in (1, 9):
        train, cal, b, c = [rows(z, horizon) for z in observed]
        params = dict(linear=choose(train, cal, LINEAR), local=choose(train, cal, LOCAL))
        selected = min(params, key=lambda k: params[k]["calibration"])
        for stage, item, noise in zip("BC", (b, c), errors[2:], strict=True):
            for family, spec in params.items():
                err = residual(train, item, spec)
                traces[horizon, stage, family] = err
                rec.append(dict(seed=seed, sigma=sigma, horizon=horizon, stage=stage, family=family,
                                chosen=family == selected, mismatch=mismatch, **spec, **summary(err)))
            if seed == 0:
                # The exact phase-aligned pseudo-random intensity sequence is shared.
                traces[horizon, stage, "known"] = noise[item[0]]
    return rec, traces


def paired(a, b, rng):
    n = len(a)
    starts = rng.integers(n, size=(999, (n+127)//128))
    idx = ((starts[:, :, None]+np.arange(128)) % n).reshape(999, -1)[:, :n]
    return np.quantile(depth(b[idx])-depth(a[idx]), [.025, .975])


def run(download=False):
    pin("lab_lock.json", LAB, download)
    sections = source(download)
    result, samples, traces = [], {}, {}
    for sigma in (0., .01, .05):
        records, signals = compare_hosts(sections, sigma, np.random.default_rng(8648), -1, 0.)
        result.extend(records)
        if sigma == .01:
            traces = signals
    for seed in range(N):
        rng = np.random.default_rng([54281, seed])
        copies, mismatch = zip(*(randomized(x, rng) for x in sections))
        records, signals = compare_hosts(copies, .01, np.random.default_rng(8648), seed, max(mismatch))
        result.extend(records)
        if seed == 0:
            samples.update(signals)
    full = pd.DataFrame(result)
    rng = np.random.default_rng(4281)
    derived, archive = [], {}
    for h in (1, 9):
        for st in "BC":
            group = full[(full.horizon == h) & (full.stage == st) & (full.sigma == .01)]
            null = group[(group.seed >= 0) & group.chosen].d10.to_numpy()
            assert len(null) == N
            a, b = [traces[h, st, k] for k in ("local", "linear")]
            known = samples[h, st, "known"]
            for name, vec in (("local", a), ("linear", b), ("known", known)):
                archive[f"h{h}_{st}_{name}"] = vec
            lo, hi = paired(a, b, rng)
            beat = int((null <= depth(a)).sum())
            passed = depth(a) <= .8*min(depth(b), np.median(null)) and beat <= 1
            derived.append(dict(horizon=h, stage=st, local=depth(a), linear=depth(b),
                                known=depth(known), random=np.median(null), near=beat,
                                difference_low=lo, difference_high=hi, passed=bool(passed)))
    return full, pd.DataFrame(derived), archive


if __name__ == "__main__":
    frame, derived, traces = run(True)
    save("laboratory", frame)
    save("comparison", derived)
    dest = HERE/"errors.npz"
    if not dest.exists():
        np.savez_compressed(dest, **traces)
    print(derived.round(5).to_string(index=False))
    print(frame[(frame.seed == -1) & (frame.sigma == .01)].round(4).to_string(index=False))
