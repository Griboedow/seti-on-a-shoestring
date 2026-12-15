"""Frozen sector receiver and additive, single-bin sensitivity experiments."""
from pathlib import Path
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
MAP = HERE.parent/"pulsar_map"
sys.path.insert(0, str(HERE.parent/"sector_reference"))
import angles

REF = json.loads((MAP/"forecast.json").read_text())
TARGETS = np.asarray(REF["samples"])
RMS = np.asarray(REF["rms"])
SPINS = np.arange(32)[None, :] + np.array([64, 264, 550])[:, None]
TAU = 2*np.pi
ORDERS = np.arange(1, 17)
REPEATS = 4


def scan(x):
    """x has shape (bin, block, gate, spin), raw complex coefficients."""
    x = x.astype(complex, copy=False)
    assert x.shape[2:] == (2, 32) and np.all(np.isfinite(x)) and np.all(x != 0)
    n, groups = x.shape[:2]
    amp = (abs(x)**2).mean(axis=-1)
    ratio = (amp[:, :, 0]/amp[:, :, 1])[:, :, None]
    on, off = np.moveaxis(np.angle(x), 2, 0)
    bounds = tuple(range(0, groups*32+1, 32))
    r, o = (angles.scan(v.reshape(n, -1), bounds=bounds) for v in (on, off))
    # With one block per row, the initial phase projection equals |Aoff|.
    # Boff also needs its unconstrained magnitude, independently in each block.
    of = np.exp(1j*off)
    da = of[:, :, :-1]**2*of[:, :, 1:].conj()
    db = of[:, :, :-2]**4*of[:, :, 2:].conj()
    def envelope(d):
        return abs((d[..., None]**ORDERS).mean(axis=2))
    oa, ob = envelope(da), envelope(db)
    np.testing.assert_allclose(oa[:, 0], o["one"][:, 0], atol=1e-12)
    raw = abs(np.exp(1j*on).mean(axis=2))[:, :, None]
    a, b, w = (r[k] for k in ("one", "two", "width"))
    power = ratio >= 2
    projections = (a >= .35) & (b >= .18)
    contrast = (a >= oa+.15) & (b >= ob+.15)
    core = power & projections & contrast
    spread = core & (w <= .25)
    ok = spread & (raw <= .40)
    first = ok[:, 0]
    pick = np.where(first.any(axis=1), first.argmax(axis=1)+1, 0)
    score = np.where(pick > 0, a[np.arange(n), 0, pick-1], -np.inf)
    return dict(ratio=ratio, raw=raw, axis=r["axis"], a=a, b=b, width=w, off_a=oa, off_b=ob,
                power=power, projections=projections, contrast=contrast, core=core,
                spread=spread, ok=ok, pick=pick, score=score)


def ranking(r, bins):
    # Lexicographic order, strongest admitted discovery projection first.
    ranked = np.lexsort((bins, -r["score"]))
    return ranked[r["pick"][ranked] > 0]


def forecast(r, bins):
    ranked = ranking(r, bins)
    out = []
    for i in ranked:
        m = int(r["pick"][i])
        out.append(dict(bin=int(bins[i]), order=m, score=float(r["score"][i]),
                        phi=float(r["axis"][i, m-1]),
                        eligible=ORDERS[r["ok"][i, 0]].tolist()))
    return out


def rivals(r, bins):
    scores = np.full(len(TARGETS), -np.inf)
    ids = np.full(len(TARGETS), -1)
    for i in ranking(r, bins)[:2]:
        replace = (ids < 0) & (TARGETS != bins[i])
        ids[replace], scores[replace] = bins[i], r["score"][i]
    return scores, ids


def measured():
    return np.stack([np.load(MAP/f"{s}_noise.npy") for s in "GHI"]).transpose(3, 0, 1, 2)


def waveforms(m, repeat):
    n = len(TARGETS)
    rng = np.random.default_rng([84113, m, repeat])
    length = int(SPINS.max())+1
    alpha = rng.uniform(-np.pi, np.pi, (n, 1, 1))
    k = rng.integers(m, size=(n, length))[:, SPINS]
    u = angles.fractions(rng.integers(2, size=(n, length+51)))[:, SPINS]
    independent = rng.random(size=u.shape)
    phase = rng.integers(256, size=(n, 1))
    t = np.arange(length+51)+phase
    wheel = angles.fractions(angles.cycle()[t % 256])[:, SPINS]
    labels = t[:, SPINS] % m
    theta = alpha + TAU*(k+u)/m
    for amp in (2, 4, 8, 16):
        yield "double", amp, theta, k, alpha
    yield "common", 8, theta, k, alpha
    yield "independent", 8, alpha+TAU*(k+independent)/m, k, alpha
    shifted = theta.copy()
    shifted[:, 2] += np.pi/m
    yield "shift_I", 8, shifted, k, alpha
    yield "psk", 8, alpha+TAU*(k+.5)/m, k, alpha
    yield "carrier", 8, alpha+.71*SPINS, None, alpha
    yield "fixed_sector", 8, alpha+TAU*u/m, None, alpha
    yield "clock_table", 8, alpha+TAU*(labels+wheel)/m, None, alpha


def labels_correct(m, x, k, alpha, r, center=False):
    """Conditional on known bin, order and nearest global naming convention."""
    phase = np.angle(x[:, :, 0])
    axis = r["axis"][:, m-1]
    if center:
        axis = np.angle(np.exp(1j*m*phase[:, 0]).mean(axis=1))-np.pi
    error = angles.wrap((axis[:, None, None]-m*alpha)/TAU)
    pred = np.floor((phase[:, 1:]-alpha)*(m/TAU)-error).astype(int) % m
    return (pred == k[:, 1:]).sum(axis=(1, 2))


def replay(m, case, amp, theta, k, alpha, backgrounds, rival):
    tone = amp*RMS[:, None, None]*np.exp(1j*theta)
    x = backgrounds.astype(complex)
    x[:, :, 0] += tone
    if case == "common":
        x[:, :, 1] += tone
    r = scan(x)
    best, other = rival
    won = (r["pick"] > 0) & ((r["score"] > best) |
                             ((r["score"] == best) & (TARGETS < other)))
    lives = r["ok"].all(axis=1)
    exact_grid = lives[:, m-1]
    passed = won & lives[np.arange(len(TARGETS)), r["pick"]-1]
    exact = passed & (r["pick"] == m)
    picked = r["pick"] == m
    lower = exact_grid & ~picked
    assert np.all(r["pick"][lower] < m) and np.all(r["pick"][lower] > 0)
    correct = labels_correct(m, x, k, alpha, r) if k is not None else np.zeros(len(x), int)
    psk = labels_correct(m, x, k, alpha, r, True) if case == "psk" else np.zeros(len(x), int)
    return dict(trials=len(x), g_multiple=(r["ok"][:, 0].sum(axis=1) > 1).sum(),
                grid_core=r["core"][:, :, m-1].all(axis=1).sum(),
                grid_spread=r["spread"][:, :, m-1].all(axis=1).sum(),
                grid_all=exact_grid.sum(), lost_lower=lower.sum(),
                lost_rival=(exact_grid & picked & ~won).sum(), acquired=won.sum(),
                passed=passed.sum(), single=(passed & (r["pick"] == 1)).sum(),
                harmonic=(passed & (r["pick"] > m) & (r["pick"] % m == 0)).sum(),
                exact=exact.sum(), labels=(64*len(x) if k is not None else 0),
                correct=correct.sum(), exact_correct=correct[exact].sum(),
                psk_labels=(64*len(x) if case == "psk" else 0), psk_correct=psk.sum())


def sensitivity(r, bins):
    backgrounds = measured()
    rival = rivals(r, bins)
    totals = {}
    for m in (2, 4, 8):
        for repeat in range(REPEATS):
            for args in waveforms(m, repeat):
                key = (m, args[0], args[1])
                row = replay(m, *args, backgrounds, rival)
                if key not in totals:
                    totals[key] = {k: 0 for k in row}
                for col, value in row.items():
                    totals[key][col] += int(value)
    return [dict(order=m, case=case, amp=amp, **row)
            for (m, case, amp), row in totals.items()]
