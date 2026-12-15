"""Analytic model, fixed replay, and optional trajectory of the selected pump."""
from pathlib import Path
import numpy as np


HERE = Path(__file__).resolve().parent
N = 4160
DELTA = np.pi/32
SIGMA = DELTA/2


def digits(rng):
    # The binary point moves one bit every step. Expanding one float would run out of bits.
    bits = rng.integers(2, size=N+51, dtype=np.int64)
    weights = 1 << np.arange(51, -1, -1)
    fraction = (np.lib.stride_tricks.sliding_window_view(bits, 52) @ weights) / 2.**52
    return 2*np.pi*fraction * np.where(np.arange(N) % 2, -1., 1.)


def forced(signs, p):
    # Delta is 1/64 turn. Contributions six or more updates old vanish modulo a turn.
    u = np.zeros(N, dtype=int)
    u[1::p] = signs[:len(u[1::p])]
    phase = np.zeros(N, dtype=int)
    for lag in range(1, 6):
        phase[lag:] += (-2)**lag * u[:-lag]
    return (phase % 64)*DELTA


def table(p):
    # Start on the antisymmetric orbit x[p] = -x[0], in exact rational delta units.
    den = 1 + (-2)**p
    start = a = -(-2)**(p-1)
    samples = []
    for t in range(2*p):
        samples.append(a)
        command = int(t == 1) - int(t == p+1)
        a = -2*(a + den*command)
    assert a == start
    return np.array(samples)*DELTA/den


def records(p, trial, noisy=True):
    rng = np.random.default_rng([21361, p, trial])
    signs = 2*rng.integers(2, size=N//p+1)-1
    x = digits(rng)
    alpha, beta = rng.uniform(-np.pi, np.pi, 2)
    err = alpha + beta*np.arange(N)
    if noisy:
        err += rng.normal(0, SIGMA, N)
    return {
        "message": (x+forced(signs, p)+err, signs),
        "periodic": (np.resize(table(p), N)+err, None),
        "unforced": (x+err, None),
        "iid": (rng.uniform(-np.pi, np.pi, N)+err, None),
        "tone": (err, None),
    }


def pump(trial):
    with np.load(HERE / "pump.npz", allow_pickle=False) as archive:
        states, signs = archive["states"], archive["signs"]
    rng = np.random.default_rng([21364, trial])
    alpha, beta = rng.uniform(-np.pi, np.pi, 2)
    err = alpha + beta*np.arange(N) + rng.normal(0, SIGMA, N)
    y = np.arctan2(-states[:, 1], states[:, 0]) + err
    y[np.hypot(states[:, 0], states[:, 1]) < .1] = np.nan
    return y, signs
