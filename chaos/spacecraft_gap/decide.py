"""Conditional sign trials only. No classification of original carrier states."""
import numpy as np
from archive import TIMES, frequency

WIDTHS = (5, 10, 25, 50, 125, 250)
KICKS = (32, 64, 128, 256, 512)
READERS = {"negative":(1, 4), "passive":(-1, 2), "double_budget":(-1, 4),
           "four_reads":(1, 2)}
TAU = 2*np.pi


def frames(a, width, base):
    assert width % base == 0 and 1000 % (4*width) == 0
    return a.reshape(2, -1, 4, width//base).astype(complex).mean(axis=-1)


def partial(y):
    # No read, threshold, interpolation, centering or quality test on the missing slot.
    used = y[:, :, [0, 1, 3]]
    r = np.angle(used) @ [2., -3., 1.]
    good = (used != 0).all(axis=-1)
    level = (abs(used)**2).mean(axis=(1, 2))
    return r, good, level


def full(y):
    return np.angle(y) @ [1., -1., -1., 1.], (y != 0).all(axis=-1)


def schedule(stage, data):
    fixed = data["fixed5"]
    for width in WIDTHS:
        yield "fixed", width, frames(fixed, width, 5)
    pay = np.arange(128) % 16 != 0
    yield "fixed_subset", 10, frames(fixed[:, pay], 10, 5)
    yield "refreshed", 10, frames(data["paid10"], 10, 10)
    yield "guard", 10, frames(data["guard10"], 10, 10)
    rng = np.random.default_rng([122, TIMES[stage][0]])
    yield "uniform", 10, np.exp(1j*rng.uniform(-np.pi, np.pi, (2, 128*25, 4)))


def counts(ok, good, scheduled):
    both = ok.all(axis=1)
    agree = (ok[:, 0] == ok[:, 1]) & good.all(axis=0)
    return dict(packets=ok.shape[-1], scheduled=scheduled,
                trials=int(both.size), correct14=int(ok[:, 0].sum()), correct25=int(ok[:, 1].sum()),
                agree=int(agree.sum()), joint=int(both.sum()), both_signs=int(both.all(axis=0).sum()),
                joint_accuracy=float(both.mean()), joint_per_scheduled_s=float(both.sum()/256))


def decide(r, good, sign, gain, kick):
    # First axis is the two paired signs supplied by the experimenter.
    commands = np.array([1., -1.])[:, None, None]
    value = np.sin(sign*r+commands*(gain*kick))
    return ((value > 0) == (commands > 0)) & good & (value != 0)


def rms(r):
    return float(np.sqrt(np.mean(np.angle(np.exp(1j*r))**2)))


def score(stage, data):
    precision, results = [], []
    for option, width, y in schedule(stage, data):
        primary = partial(y)
        r, good, level = primary
        rp, gp = full(y)
        info = dict(stage=stage, mode=option, slot_ms=width)
        # Discrepancy of R about zero matters. Do not remove any fitted constant.
        residual = dict(**info, packets=y.shape[1], zero14=int((~good[0]).sum()),
                        zero25=int((~good[1]).sum()), power14=level[0], power25=level[1],
                        rms14=rms(r[0]), rms25=rms(r[1]), differential_rms=rms(r[0]-r[1]),
                        margin14=float(np.cos(8*r[0]).mean()), margin25=float(np.cos(8*r[1]).mean()))
        precision.append(residual)
        for den in KICKS:
            for name, (sign, gain) in READERS.items():
                values, use = (rp, gp) if name == "four_reads" else (r, good)
                success = decide(values, use, sign, gain, np.pi/den)
                row = counts(success, use, 128000//(4*width))
                results.append(dict(**info, divisor=den, reader=name, **row))
    f = frequency(data["pilots"])
    compare = {q["mode"]:q for q in precision if q["slot_ms"] == 10}
    contrast = [float(compare["fixed"][k]/compare["guard"][k]) for k in ("power14", "power25")]
    return precision, results, dict(contrast=contrast, paid_frequencies_hz=f.tolist())
