"""One-dimensional lens with a co-moving absorbing pattern and two DM nulls."""

import numpy as np
from scipy.constants import c, parsec

K = 4148.808  # cold-plasma delay in s for DM = 1 pc cm^-3 at 1 MHz
LENGTH = 250 * parsec  # effective distance D, m
SPEED = 1e5  # m/s
DAYS = 240
WAVE = 2 * np.pi / (SPEED * DAYS * 86400)
BETA = 0.1
SHEET = ((0, 0), (0.5, 0), (1, 0), (2, 0), (4, 0), (2, np.pi / 2))
NPHASE = 64
NNULL = 512


def scale(nu):
    """Multiplier for a curvature given in DM per day squared."""
    return c * LENGTH * K / (SPEED * nu * 86400) ** 2


def amplitude(nu):
    return BETA * nu**2 / (c * LENGTH * K * WAVE**2)


def random(index, kind):
    return np.random.default_rng([58342, index, kind])


def lens(obs, phase, days=DAYS):
    """Return δDM and the frequency-dependent ray phase at actual measurement times."""
    t = obs["mjd"]
    wave = 2 * np.pi / (SPEED * days * 86400)
    low = obs["nominal"]
    edge = obs["bw"] / (obs["ratio"] - 1)
    nu = np.linspace(edge, edge + obs["bw"], 16, axis=-1)
    q = (low / nu) ** 2
    beta = BETA * q
    assert np.max(beta) < 1  # exactly one image
    y = (2 * np.pi * ((t - 50000) / days) % (2 * np.pi))[..., None] + phase[
        :, None, None, None
    ]
    x = np.broadcast_to(y, (len(phase), *beta.shape)).copy()
    for _ in range(6):
        x -= (x + beta * np.sin(x) - y) / (1 + beta * np.cos(x))
    assert np.max(abs(x + beta * np.sin(x) - y)) < 1e-12
    a = amplitude(low) * (days / DAYS) ** 2
    dispersion = K / nu**2
    delay = dispersion * a * np.cos(x) + (x - y) ** 2 / (2 * c * LENGTH * wave**2)
    centered = dispersion - dispersion.mean(axis=-1, keepdims=True)
    dm = (delay * centered).sum(axis=-1) / (centered**2).sum(axis=-1)
    return dm, x, q


def inject(obs, index):
    phase = random(index, 2).uniform(0, 2 * np.pi, NPHASE)
    change, x, q = lens(obs, phase)
    mu = 1 / (1 + BETA * q * np.cos(x))
    for gamma, angle in SHEET:
        tau = gamma * q * (1 - np.cos(x + angle))
        gain = (mu * np.exp(-tau)).mean(axis=-1)
        yield gamma, angle, obs["dm"] + change, np.log(gain) + np.log(obs["flux"])


def nulls(obs, index, kind):
    rng = random(index, kind)
    t = obs["mjd"]
    r = (
        np.abs(np.subtract.outer(t.ravel(), t.ravel()))
        * np.sqrt(3)
        / (90 if kind == 3 else 360)
    )
    # Tiny diagonal term for nearly coincident dates in the two receivers.
    mat = np.linalg.cholesky((1 + r) * np.exp(-r) + np.eye(r.shape[0]) * 1e-12)
    sample = rng.normal(size=(NNULL, t.size)) @ mat.T
    sample = sample.reshape(NNULL, *t.shape)
    if kind == 4:
        start = rng.uniform(0, 2 * np.pi, (NNULL, 1, 1))
        sample += np.sin(2 * np.pi * t / 365.25 + start)
    return 0.001 * sample + obs["sigma"] * rng.normal(size=sample.shape)
