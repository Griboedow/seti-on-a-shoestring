"""Recompute the diagnostic with independent quadratures and check two ASKAP epochs."""

import json

import numpy as np
import pandas as pd

from controls import literals
from inputs import FILES, HERE, load, source
from motion import DURATION, read

DATA = pd.read_csv(HERE / "rotation.csv.gz")
RM = DATA.rm.to_numpy()


def transform(z, radians):
    # Centering in wavelength squared contributes only a common phase.
    response = np.cos(radians) - 1j * np.sin(radians)
    blocks = z @ response
    power = np.sum(abs(blocks) ** 2, axis=0)
    return power / (z.shape[1] * np.sum(abs(z) ** 2))


def omitted(z, radians, index):
    projections = np.exp(-1j * radians)
    total = z @ projections
    peaks = []
    for group in np.unique(index // 32):
        sub = index // 32 == group
        score = np.sum(abs(total - z[:, sub] @ projections[sub]) ** 2, axis=0)
        peaks.append(RM[np.argmax(score)])
    return min(peaks), max(peaks)


def quadrature(name):
    d = load(name)
    i, q, u = read(name, "IQU").transpose(2, 0, 1)
    scale = 1.4826 * np.median(abs(i - np.median(i, axis=1)[:, None]), axis=1)
    np.testing.assert_allclose(scale, d["sigma_i"])
    series = (q + 1j * u) / scale[:, None]
    center = FILES[name][0]
    pulse = np.mean(
        series[:, center - 16 : center + 16]
        - 0.5
        * (
            series[:, center - 144 : center - 112]
            + series[:, center + 112 : center + 144]
        ),
        axis=1,
    )
    f = d["freq"] / 1000
    seconds = (np.arange(512) - 255.5) * (DURATION[name] / 512)
    a, b, c = json.loads((HERE / "trajectory.json").read_text())
    phi = np.outer(2 * np.pi * f, a + b * seconds * 0.001 + c * (seconds * 0.001) ** 2)
    modes = []
    for subset in [slice(0, 128), slice(384, 512)]:
        y = series[:, subset]
        y = y - y.mean(axis=1, keepdims=True)
        ang = phi[:, subset]
        modes.append(
            [np.mean(y * np.cos(ang), axis=1), np.mean(y * np.sin(ang), axis=1)]
        )
    return d, pulse[None, :], np.array(modes)


def nulls(modes, l2, pulse_rm, groups, seed):
    projections = np.exp(-2j * np.outer(l2, pulse_rm + np.array([0, -214, 214])))
    bank = (modes[:, :, :, None] * projections).transpose(2, 0, 1, 3)
    rng = np.random.default_rng(seed)
    signs = 2 * rng.integers(2, size=(4095, 1024 // groups[0])) - 1
    replay = (signs[:, groups[1]] @ bank.reshape(len(bank), -1)).reshape(4095, 2, 2, 3)
    z = np.concatenate([(modes @ projections)[None, ...], replay])
    powers = (
        np.sum(abs(z) ** 2, axis=2)
        / np.sum(abs(modes) ** 2, axis=(1, 2))[None, :, None]
        / len(l2)
    )
    advantage = np.min(powers[:, :, 1:] - powers[:, :, :1], axis=1)
    values = np.max(advantage, axis=1) if seed == 8825 else advantage[:, 0]
    return np.mean(values >= values[0])


def shifted(modes, freq, pulse_rm):
    delays = np.r_[0, np.arange(5, 85, 0.5), -np.arange(5, 39, 0.5)]
    assert len(delays) == 229
    base = np.exp(-2j * (pulse_rm - 214) * (0.299792458 / freq) ** 2)
    z = np.exp(2j * np.pi * np.outer(freq, delays))
    cos, sin = modes
    response = (
        abs(((cos + 1j * sin) * base) @ z) ** 2
        + abs(((cos - 1j * sin) * base) @ z.conj()) ** 2
    )
    return np.count_nonzero(response >= response[0]), response[0] / np.median(
        response[1:]
    )


def sky(name):
    d = load(name)
    metadata = json.loads((HERE.parent / "poles" / "inputs.json").read_text())
    sb, epoch = ("58753", "epoch4") if name == "feb" else ("60091", "epoch7")

    def file(key):
        return source(14043008, key, metadata[key])

    stamp = next(
        x for x in file("J1839_ToA.tim").read_text().splitlines() if epoch in x
    )
    _, _, ts, _, _, ds = literals(file(f"SB{sb}_J1839-07_askap.pkl"))
    t = np.frombuffer(ts, "<f8") - float(stamp.split()[2]) * 86400
    raw = (
        np.frombuffer(ds, "<c8").reshape(len(t), 288, 4)[:, d["index"]].astype(complex)
    )
    valid = np.isfinite(raw).all(axis=2) & (raw != 0).all(axis=2)
    xx, xy, yx, yy = raw.real.transpose(2, 0, 1)
    pol = np.where(valid, 0.5 * ((xx - yy) + 1j * (xy + yx)), np.nan)
    left, on, right = [
        np.nanmean(pol[np.argsort(abs(t - offset))[:12]], axis=0)
        for offset in (-500, 0, 500)
    ]
    return d, ((on - (left + right) / 2) / d["sigma_i"])[None, :]


def main():
    rows = []
    tests = []
    for band in ["UHF", "S", "feb", "mar"]:
        is_ptuse = band in FILES
        if is_ptuse:
            d, pulse, modes = quadrature(band)
        else:
            d, pulse = sky(band)
        l2 = (299.792458 / d["freq"]) ** 2
        radians = 2 * np.outer(l2 - l2.mean(), RM)
        inputs = {"pulse": pulse}
        if is_ptuse:
            inputs.update(early=modes[0], late=modes[1])
        for key, z in inputs.items():
            power = transform(z, radians)
            if is_ptuse:
                np.testing.assert_allclose(
                    power, DATA[f"{band}_{key}"].to_numpy(), rtol=2e-8, atol=1.0e-10
                )
            peak = RM[np.argmax(power)]
            lo, hi = omitted(z, radians, d["index"])
            if key == "pulse":
                center = peak
                rank, ratio = np.nan, np.nan
            else:
                rank, ratio = shifted(z, d["freq"] / 1000, center)
            rows.append([band, key, peak, lo, hi, rank, ratio])
        if is_ptuse:
            for size in (16, 32, 64):
                p = nulls(
                    modes,
                    l2,
                    center,
                    (size, d["index"] // size),
                    8825 if band == "UHF" else 8826,
                )
                tests.append([band, size, p])
                if size == 32:
                    assert p == 1 / 4096
    table = pd.DataFrame(
        rows,
        columns=[
            "band",
            "gate",
            "peak",
            "omission_min",
            "omission_max",
            "delay_rank",
            "ratio",
        ],
    )
    table.to_csv(HERE / "rm_controls.csv", index=False, float_format="%.10g")
    print(table.to_string(index=False))
    cal = pd.DataFrame(tests, columns=["band", "block", "p"])
    cal.to_csv(HERE / "rm_blocks.csv", index=False, float_format="%.10g")
    print(cal)


if __name__ == "__main__":
    main()
