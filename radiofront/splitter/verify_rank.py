"""Independent direct regressions and eigenprojections for all 112 published main blocks."""

import json

import numpy as np
import pandas as pd

from inputs import HERE, load
from motion import DURATION, read


def estimate(phase, y):
    # Explicit time and channel indicators replace the fixed-effects projection.
    nt, nf = phase.shape
    time = np.repeat(np.eye(nt), nf, axis=0)
    channel = np.tile(np.eye(nf)[:, :-1], (nt, 1))
    angle = phase.ravel()
    x = np.column_stack([np.cos(angle), np.sin(angle), time, channel])
    gram = x.T @ x
    rhs = x.T @ y.reshape(-1, 4)
    coeff = np.linalg.solve(gram, rhs)
    i, q, u, v = (coeff[0] - 1j * coeff[1]) / 2
    return np.array([[i + q, u + 1j * v], [u - 1j * v, i - q]])


def projections(h):
    axis = np.linalg.eigh(h @ h.conj().T)[1][:, -1]
    return [h, np.outer(axis, axis.conj()) @ h, np.eye(2) * np.mean(np.diag(h))]


def check():
    table = pd.read_csv(HERE / "rank_blocks.csv").query('test=="main"')
    curve = json.loads((HERE / "trajectory.json").read_text())
    for band in ["UHF", "S"]:
        params = load(band)
        raw = read(band, "IQUV")
        indices = params["index"]
        times = (
            np.linspace(-0.5 + 0.5 / 512, 0.5 - 0.5 / 512, 512) * DURATION[band] / 1000
        )
        delay = np.polyval(curve[::-1], times)
        phase = np.outer(delay, 2 * np.pi * params["freq"] / 1000)
        for row in table[table.band == band].itertuples():
            gate = slice(0, 128) if row.quarter == "early" else slice(384, 512)
            halves = []
            for side in [0, 1]:
                cols = (indices // 32 == row.block) & (indices % 2 == side)
                v = (
                    raw[cols, gate, :] / params["sigma_i"][cols, None, None]
                ).transpose(1, 0, 2)
                h = estimate(phase[gate][:, cols], v)
                halves.append(h)
            a, b = halves
            norm = 0.5 * (np.linalg.norm(a) ** 2 + np.linalg.norm(b) ** 2)
            gains = [
                norm - 0.5 * (np.linalg.norm(ah - b) ** 2 + np.linalg.norm(bh - a) ** 2)
                for ah, bh in zip(projections(a), projections(b), strict=True)
            ]
            np.testing.assert_allclose(
                [norm, *gains, gains[0] - gains[1]],
                [row.norm, row.full, row.rank_one, row.trace, row.gain_second],
                rtol=1e-8,
                atol=1.0e-11,
            )
    print("Independent polarization estimates verified", len(table), "blocks")


if __name__ == "__main__":
    check()
