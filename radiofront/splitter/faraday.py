"""Measure the Faraday spectrum away from the peak along a specified delay curve."""

import json

import numpy as np
import pandas as pd

from inputs import FILES, HERE, load
from motion import DURATION, read

RM = np.linspace(-500, 500, 4001)
OFFSETS = np.array([-214.0, 214.0])
N = 64


def modes(band, d):
    y = read(band, "QU")
    pol = (y[:, :, 0] + 1j * y[:, :, 1]) / d["sigma_i"][:, None]
    center = FILES[band][0]
    left, on, right = [
        pol[:, j - 16 : j + 16].mean(axis=1)
        for j in (center - 128, center, center + 128)
    ]
    pulse = on - 0.5 * (left + right)
    t = (np.arange(512) + 0.5 - 256) * DURATION[band] / 512000
    params = np.array(json.loads((HERE / "trajectory.json").read_text()))
    phase = (
        2
        * np.pi
        * d["freq"][:, None]
        / 1000
        * np.polynomial.polynomial.polyval(t, params)
    )
    rows = []
    for block in (slice(0, 128), slice(384, 512)):
        x = pol[:, block]
        w = x - x.mean(axis=1)[:, None]
        rows.append(
            np.array(
                [
                    np.mean(w * np.exp(1j * sign * phase[:, block]), axis=1)
                    for sign in (-1, 1)
                ]
            )
        )
    return pulse[None, :], np.array(rows)


def power(x, templates):
    shape = x.shape
    z = x.reshape(-1, shape[-1]) @ templates.T
    z = z.reshape(*shape[:-1], len(templates))
    divisor = np.sum(abs(x) ** 2, axis=(-1, -2)) * shape[-1]
    return np.sum(abs(z) ** 2, axis=-2) / divisor[..., None]


class Synthesis:
    def __init__(self, band, seed):
        self.band = band
        d = load(band)
        self.wave = (299.792458 / d["freq"]) ** 2
        self.resolution = np.pi / np.ptp(self.wave)
        self.bank = self.templates(RM)
        pulse, self.x = modes(band, d)
        self.source = power(pulse, self.bank)
        self.rm = RM[np.argmax(self.source)]
        self.target = self.rm + OFFSETS
        self.test = self.templates(np.r_[self.rm, self.target])
        idx = d["index"] // 32
        occupied, first = np.unique(idx, return_index=True)
        contributions = self.x[:, :, None, :] * self.test
        blocks = np.add.reduceat(contributions, first, axis=-1)
        rng = np.random.default_rng(seed)
        signs = 2 * rng.integers(2, size=(4095, 32))[:, occupied] - 1
        z = (signs @ blocks.reshape(-1, len(occupied)).T).reshape(4095, 2, 2, 3)
        normal = np.sum(abs(self.x) ** 2, axis=(1, 2)) * self.x.shape[-1]
        null = np.sum(abs(z) ** 2, axis=2) / normal[None, :, None]
        self.reference = self.advantage(null)
        self.spectra = power(self.x, self.bank)

    def templates(self, values):
        return np.exp(-2j * values[:, None] * self.wave[None, :])

    @staticmethod
    def advantage(values):
        return (values[..., 1:] - values[..., :1]).min(axis=-2)

    def evaluate(self, data, sign=None):
        measured = power(data, self.test)
        best = RM[np.argmax(power(data, self.bank), axis=-1)]
        diff = self.advantage(measured)
        if sign is None:
            code = np.argmax(diff, axis=1)
            reference = self.reference.max(axis=1)[:, None]
        else:
            code = np.array(sign)
            reference = self.reference[:, code]
        target = self.target[code]
        improvement = diff[np.arange(len(data)), code]
        p = (1 + np.sum(reference >= improvement, axis=0)) / 4096
        qualifies = (improvement > 0) & (
            np.max(abs(best - target[:, None]), axis=1) <= self.resolution
        )
        qualifies &= p <= (0.01 if sign is None else 0.05)
        return code, qualifies, measured, best, improvement, p

    def experiment(self, offset, rng):
        phase = rng.uniform(0, 2 * np.pi, (N, 2, 2, 1))
        strength = 2 * np.sqrt(np.mean(abs(self.x) ** 2, axis=-1, keepdims=True))
        injected = strength * np.exp(1j * (phase + 2 * (self.rm + offset) * self.wave))
        return self.x + injected


def main():
    low = Synthesis("UHF", 8825)
    high = Synthesis("S", 8826)
    choice = None
    measured = []
    spectra = {"rm": RM}
    for model in [low, high]:
        choice, ok, values, best, adv, p = model.evaluate(model.x[None, ...], choice)
        spectra[model.band + "_pulse"] = model.source
        for i, label in enumerate(["early", "late"]):
            spectra[model.band + "_" + label] = model.spectra[i]
            same, minus, plus = values[0, i]
            measured.append(
                [
                    model.band,
                    label,
                    model.rm,
                    model.resolution,
                    best[0, i],
                    model.target[choice[0]],
                    same,
                    minus,
                    plus,
                    adv[0],
                    p[0],
                    ok[0],
                ]
            )
    results = pd.DataFrame(
        measured,
        columns=[
            "band",
            "quarter",
            "pulse_rm",
            "resolution",
            "peak",
            "target",
            "same",
            "minus",
            "plus",
            "advantage",
            "p",
            "pass",
        ],
    )
    results.to_csv(HERE / "faraday.csv", index=False, float_format="%.10g")
    pd.DataFrame(spectra).to_csv(
        HERE / "rotation.csv.gz",
        index=False,
        float_format="%.9g",
        compression={"method": "gzip", "mtime": 0},
    )
    print(results.to_string(index=False), flush=True)
    rng = np.random.default_rng(8827)
    rows = []
    for offset in (214, -214, 0):
        sign, lo, *_ = low.evaluate(low.experiment(offset, rng))
        _, hi, *_ = high.evaluate(high.experiment(offset, rng), sign)
        rows.append(
            [
                offset,
                lo.sum(),
                hi.sum(),
                (lo & hi).sum(),
                np.count_nonzero(lo & hi & (OFFSETS[sign] == offset)),
            ]
        )
    trials = pd.DataFrame(rows, columns=["delta_rm", "uhf", "s", "joint", "correct"])
    trials.to_csv(HERE / "faraday_recovery.csv", index=False)
    print(trials)


if __name__ == "__main__":
    main()
