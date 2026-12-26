"""Predict a V interference comb across a frequency gap with no phase adjustment."""

import json
import sys

import numpy as np
import pandas as pd

from inputs import HERE, load

DELAYS = np.arange(1200, 16001) / 40
NTRIAL = 128


def basis(d, stokes):
    f = d["freq"]
    x = (f - f.mean()) / f.std()
    cols = np.polynomial.polynomial.polyvander(x, 3)
    if stokes == "v":
        cols = np.column_stack([cols, d["i"]])
    scale = d["sigma_" + stokes]
    return scale, np.linalg.qr(cols / scale[:, None], mode="reduced")[0]


def filter_rows(y, b):
    scale, q = b
    w = y / scale[None, :]
    return w - (w @ q) @ q.T


def ripple(d, tau, case="linear"):
    x = d["freq"][None, :]
    k = np.atleast_1d(tau)[:, None] / 1000
    phase = 2 * np.pi * k * x
    slopes = np.ones_like(x)
    if case == "plasma":
        # Match both phase and d(phase)/df at the reference frequency.
        ref = 816.0
        phase = 2 * np.pi * k * ref * (1.5 - 0.5 * (ref / x) ** 2)
        slopes = (ref / x) ** 3
    if case == "quarter":
        phase += np.pi / 2
    return d["env"][None, :] * np.sinc(k * d["width"][None, :] * slopes) * np.sin(phase)


def templates(d, tau, b):
    t = filter_rows(ripple(d, tau), b)
    return t / np.linalg.norm(t, axis=1)[:, None]


def residual(y, b):
    r = filter_rows(np.atleast_2d(y), b)
    return r / np.sqrt(np.mean(r * r, axis=1))[:, None]


def at_delay(t, r):
    return np.sum(t * r, axis=1)


def blocks(d, t, size, high):
    y = residual(d["v"], basis(d, "v"))[0]
    group = d["index"] // size
    occupied, first = np.unique(group, return_index=True)
    total = np.add.reduceat(t * y, first, axis=1)
    n = 4095 if high else 2047
    rng = np.random.default_rng(8822 if high else 8821)
    signs = (2 * rng.integers(2, size=(n, 1024 // size)) - 1).astype(float)
    return signs[:, occupied] @ total.T


def max_reference(d, t, size):
    return np.abs(blocks(d, t, size, False)).max(axis=1)


def upper_rank(d, t, signed, size):
    null = blocks(d, t, size, True)
    return (1 + (null >= signed[None, :]).sum(axis=0)) / (len(null) + 1)


def controls(d, t, vbasis, tau, extra):
    ibasis = basis(d, "i")
    icontrol = templates(d, tau, ibasis)
    return {
        "I": at_delay(icontrol, residual(d["i"], ibasis)),
        "blank": at_delay(t, residual(d["blank"], vbasis)),
        "first": at_delay(t, residual(d["first"] + extra, vbasis)),
        "last": at_delay(t, residual(d["last"] + extra, vbasis)),
    }


def decision(full, sign, p, c):
    return (
        (p <= 0.01)
        & (sign * full > 0)
        & (sign * c["first"] > 0)
        & (sign * c["last"] > 0)
        & (np.abs(full) > np.maximum(np.abs(c["I"]), np.abs(c["blank"])))
    )


def choose():
    low = load("UHF")
    b = basis(low, "v")
    bank = templates(low, DELAYS, b)
    scores = bank @ residual(low["v"], b)[0]
    k = np.argmax(abs(scores))
    value = scores[k]
    tau = DELAYS[k : k + 1]
    sign = np.sign(value)
    c = controls(low, bank[k : k + 1], b, tau, 0)
    forecast = {
        "channels": len(low["v"]),
        "tau": float(tau[0]),
        "index": int(k),
        "score": float(value),
        "sign": int(sign),
        **{key: float(v[0]) for key, v in c.items()},
    }
    for size in (16, 32):
        null = max_reference(low, bank, size)
        forecast["p" + str(size)] = float(
            (1 + (null >= abs(value)).sum()) / (len(null) + 1)
        )
    forecast["passed"] = bool(decision(value, sign, forecast["p16"], c)[0])
    text = json.dumps(forecast, indent=2, sort_keys=True)
    print(text)
    (HERE / "forecast.json").write_text(text + "\n")


def check():
    forecast = json.loads((HERE / "forecast.json").read_text())
    high = load("S")
    b = basis(high, "v")
    tau = np.array([forecast["tau"]])
    sign = forecast["sign"]
    t = templates(high, tau, b)
    value = at_delay(t, residual(high["v"], b))
    c = controls(high, t, b, tau, 0)
    report = {
        "channels": len(high["v"]),
        "tau": float(tau[0]),
        "score": float(value[0]),
        "sign": sign,
        **{key: float(v[0]) for key, v in c.items()},
    }
    for size in (16, 32):
        report["p" + str(size)] = float(
            upper_rank(high, sign * t, sign * value, size)[0]
        )
    report["passed"] = bool(decision(value, sign, report["p16"], c)[0])
    report["joint"] = bool(report["passed"] and forecast["passed"])
    text = json.dumps(report, indent=2, sort_keys=True)
    print(text)
    (HERE / "test.json").write_text(text + "\n")


def sensitivity():
    low = load("UHF")
    high = load("S")
    bl, bh = basis(low, "v"), basis(high, "v")
    bank = templates(low, DELAYS, bl)
    reference = max_reference(low, bank, 16)
    rng = np.random.default_rng(8823)
    tau = rng.uniform(30, 400, NTRIAL)
    direction = rng.choice([-1, 1], NTRIAL)
    scenarios = [
        ("3pct", 0.03),
        ("10pct", 0.1),
        ("30pct", 0.3),
        ("plasma", 0.3),
        ("quarter", 0.3),
        ("reversed", 0.3),
    ]
    frames = []
    for case, amplitude in scenarios:
        lowextra = ripple(low, tau, case) * direction[:, None] * amplitude
        highextra = ripple(high, tau, case) * direction[:, None] * amplitude
        if case == "reversed":
            highextra *= -1
        z = residual(low["v"] + lowextra, bl) @ bank.T
        k = np.argmax(abs(z), axis=1)
        chosen = DELAYS[k]
        zl = z[np.arange(NTRIAL), k]
        sign = np.sign(zl)
        pl = (1 + (reference[:, None] >= abs(zl)).sum(axis=0)) / (len(reference) + 1)
        cl = controls(low, bank[k], bl, chosen, lowextra)
        lowpass = decision(zl, sign, pl, cl)
        t = templates(high, chosen, bh)
        zh = at_delay(t, residual(high["v"] + highextra, bh))
        ph = upper_rank(high, t * sign[:, None], sign * zh, 16)
        ch = controls(high, t, bh, chosen, highextra)
        highpass = decision(zh, sign, ph, ch)
        joint = highpass & lowpass
        right = (abs(tau - chosen) <= 0.1) & (sign == direction)
        frames.append(
            pd.DataFrame(
                {
                    "case": case,
                    "tau": tau,
                    "sign": direction,
                    "chosen": chosen,
                    "chosen_sign": sign,
                    "uhf": zl,
                    "s": zh,
                    "p_uhf": pl,
                    "p_s": ph,
                    "low": lowpass,
                    "high": highpass,
                    "joint": joint,
                    "right": joint & right,
                }
            )
        )
    out = pd.concat(frames, ignore_index=True)
    out.to_csv(HERE / "sensitivity.csv", index=False, float_format="%.10g")
    print(out.groupby("case", sort=False)[["low", "high", "joint", "right"]].sum())


if __name__ == "__main__":
    {"choose": choose, "check": check, "sensitivity": sensitivity}[sys.argv[1]]()
