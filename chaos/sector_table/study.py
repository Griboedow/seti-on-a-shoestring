"""Strictly periodic sector controls. All times are native ticks."""
import csv
import hashlib
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"sector_track"))
sys.path.insert(0, str(HERE.parent/"bright_grid"))
from tracker import score, support, effective
from exposure import weights, split


N = 1536
NAMES = ("FRB20190624B", "FRB20190423A", "FRB20190617A")
OFFSETS = np.array([.335, -1.47])[:, None]
METHODS = ("constant", "affine")
FIXED = {
    "six_cancel": (1, 9, "111000"),
    "six_both": (1, 9, "001100"),
    "six_fixed": (1, 9, "000000"),
    "six_linear": (1, 9, "010101"),
    "ten": (1, 11, "0011001100"),
    "five": (3, 31, "00110"),
    "psk": (0, 1, "111000"),
}


def pin(create=False):
    rec = {}
    for key in ("protocol.md", "study.py", "../sector_track/tracker.py",
                "../bright_grid/exposure.py", "../bright_grid/lock.py",
                "../chime_grid/profiles.npz", "../chime_grid/masks.json"):
        blob = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            blob = blob.replace(b"\r\n", b"\n")
        rec[key] = hashlib.sha256(blob).hexdigest()
    f = HERE/"plan.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(rec, sort_keys=True, indent=2)+"\n").encode())
    if rec != json.loads(f.read_text()):
        raise ValueError("A locked input changed")


def cycle(p, q):
    out = [p]
    while (j := 2*out[-1] % q) != p:
        out.append(j)
    return np.array(out, dtype=int)


def orbits():
    """Represent each orbit once by its smallest numerator at the given period."""
    for length in range(1, 7):
        den = 2**length-1
        used = set()
        for a in range(den):
            if a in used:
                continue
            group = cycle(a, den)
            used.update(group.tolist())
            if len(group) != length:
                continue
            g = int(np.gcd(a, den))
            z = np.exp(2j*np.pi*group/den)
            d, e = (z**3).mean(), (z**15).mean()
            yield dict(period=length, numerator=a//g, denominator=den//g,
                       width=f"{abs(z.mean()):.10f}", reverse_one=f"{abs(d):.10f}",
                       reverse_two=f"{(e*np.exp(-3j*np.angle(d))).real:.10f}"
                       if abs(d) > 1e-10 else "")


def angle(p, q, word, count, labels=None):
    k = np.array(list(word), dtype=int)
    u = cycle(p, q)/q if q > 1 else np.array([.5])
    t = np.arange(N) + np.arange(count)[:, None]
    k = k[t % len(k)] if labels is None else labels
    return (np.pi*(k+u[t % len(u)]))[:, None, :]


def draws():
    rng = np.random.default_rng(67239)
    alpha = rng.uniform(-np.pi, np.pi, (24, 2, 1))
    noise = np.deg2rad(rng.normal(size=(24, 2, N)))
    labels = rng.integers(2, size=(24, N))
    return alpha, noise, labels


def harmonic(strength, width, resolution=256):
    t = np.arange(6) + np.arange(64)[:, None]/64
    if width:
        t = t[..., None]+width*((np.arange(resolution)+.5)/resolution-.5)
    y = np.pi+(np.pi/9)*(2*np.sqrt(3)*np.sin(np.pi*t/3)+strength*np.cos(np.pi*t))
    x = np.exp(1j*y)
    if width:
        x = x.mean(axis=-1)
    assert np.min(abs(x)) > 1e-8
    return np.angle(x)[:, None, np.arange(N) % 6]+OFFSETS


def repeat(y, w, cut):
    """Lagged raw-angle agreement. Use endpoints at exact native separations."""
    hits = np.zeros(len(y), dtype=bool)
    available = 0
    for lag in range(1, 11):
        u = np.minimum(w[cut:-lag], w[cut+lag:])
        if effective(u) < 32-1e-9:
            continue
        available += 1
        co = np.cos(y[..., cut+lag:]-y[..., cut:-lag])
        hits |= ((co*u).sum(axis=-1)/u.sum()).min(axis=1) >= .80
    return hits, available


def eligible(w, cut):
    return all(meta["eligible"] for _, _, meta in support(w, cut))


def evaluate(y, w, blank=None):
    cut, back = split(w), split(w[::-1])
    ready = eligible(w, cut) and eligible(w[::-1], back)
    pos = score(y, w, cut, 2)
    neg = score(y[..., ::-1], w[::-1], back, 2)
    veto = score(blank, w, cut, 2) if blank is not None else None
    repeated, lags = repeat(y, w, cut)
    rows = {}
    for method in METHODS:
        f, r = pos[method], neg[method]
        bad = bool(veto[method]["passed"][0]) if veto else False
        yes = f["passed"] & ~r["passed"] & (not bad)
        flags = dict(forward=f["passed"], reverse=r["passed"],
                     both=f["passed"] & r["passed"],
                     reverse_angles=r["early"] & r["late"], reverse_labels=r["labels"],
                     directional=yes, after_repeat=yes & ~repeated)
        rows[method] = dict(trials=len(y), eligible=int(ready),
                            blank=int(bad) if veto else "", lags=lags, repeat=int(repeated.sum()),
                            **{k: int(v.sum()) if ready and (k != "after_repeat" or lags == 10)
                               else "" for k, v in flags.items()})
    return rows, pos, neg


def records():
    masks = json.loads((HERE.parent/"chime_grid"/"masks.json").read_bytes())
    with np.load(HERE.parent/"chime_grid"/"profiles.npz", allow_pickle=False) as archive:
        for name in NAMES:
            x, off = archive[name+"_p"]
            assert x.shape == off.shape == (2, N)
            w, _ = weights(x, off)
            assert split(w) == masks[name]["weights"]["cut"]
            assert split(w[::-1]) == masks[name]["weights"]["reverse_cut"]
            yield name, np.angle(x), w, np.angle(off)


def all_words():
    words = ["".join(w) for w in itertools.product("01", repeat=6)]
    y = np.concatenate([angle(1, 9, word, 1) for word in words])+OFFSETS
    return words, y


def cases():
    weights1 = np.ones(N)
    yield "exact", "all_words", all_words()[1], weights1, None
    alpha, noise, labels = draws()
    for name, params in FIXED.items():
        yield "noise", name, angle(*params, 24)+alpha+noise, weights1, None
    yield "noise", "fresh", angle(1, 9, "0", 24, labels)+alpha+noise, weights1, None
    for strength, width in itertools.product((0, 1), (0, .25, 1)):
        yield "harmonic", f"H{strength}_width{width}", harmonic(strength, width), weights1, None
    for name, host, w, off in records():
        for model, params in FIXED.items():
            n = len(params[2])
            yield name, model, angle(*params, n)+OFFSETS+host, w, off
        yield name, "fresh", angle(1, 9, "0", 24, labels)+alpha+host, w, off


def results():
    for name, model, y, w, off in cases():
        rows, _, _ = evaluate(y, w, off)
        for method, row in rows.items():
            yield dict(record=name, model=model, method=method, **row)


def reproduce(create=False):
    pin()
    for filename, rows in (("orbits.csv", list(orbits())), ("results.csv", list(results()))):
        path = HERE/filename
        if create and not path.exists():
            with path.open("x", encoding="utf-8", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        with path.open(encoding="utf-8", newline="") as src:
            saved = list(csv.DictReader(src))
        assert saved == [{k: str(v) for k, v in row.items()} for row in rows], filename
    print("All period classes and directional, label, exposure and repeat outcomes reproduced.")


if __name__ == "__main__":
    if "--lock" in sys.argv:
        pin(True)
    else:
        reproduce("--create" in sys.argv)
