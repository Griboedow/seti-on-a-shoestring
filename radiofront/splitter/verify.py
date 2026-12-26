"""Recalculate the complete UHF bank and fixed-delay scores by normal equations."""

import json

import numpy as np
import pandas as pd

from inputs import HERE, load

TAU = 44.225


def regress(data, kind):
    scale = data["sigma_" + kind]
    x = data["freq"] / np.median(data["freq"]) - 1
    x /= np.max(abs(x))
    cols = [np.ones_like(x), x, x * x, x * x * x]
    if kind == "v":
        cols.append(data["i"] / np.median(data["i"]))
    design = np.array(cols).T / scale[:, None]
    left = np.linalg.solve(design.T @ design, design.T)

    def remove(raw):
        y = raw / scale
        return y - (y @ left.T) @ design.T

    return remove


def template(data, tau):
    omega = 2 * np.pi * np.atleast_1d(tau)[:, None] * 1e-3
    # Analytic integral of sin(omega * frequency) over a rectangular channel.
    center, width = data["freq"], data["width"]
    return (
        data["env"]
        * (np.cos(omega * (center - width / 2)) - np.cos(omega * (center + width / 2)))
        / (omega * width)
    )


def calculate(data, k, tau):
    remove = regress(data, "i" if k == "i" else "v")
    t = remove(template(data, tau))
    y = remove(data[k])
    coeff = (t @ y) / (t * t).sum(axis=1)
    scores = (t @ y) * np.sqrt(len(y) / (y @ y)) / np.linalg.norm(t, axis=1)
    return coeff, scores


def check_tables():
    askap = pd.read_csv(HERE / "ASKAP.csv").query("added==0").set_index("epoch")
    amplitudes = pd.read_csv(HERE / "amplitudes.csv").set_index("band")
    for band in ["UHF", "S", "feb", "mar"]:
        d = load(band)
        if band in ["UHF", "S"]:
            path = "forecast.json" if band == "UHF" else "test.json"
            fit = json.loads((HERE / path).read_text())
            amplitude = amplitudes.loc[band, "amplitude"]
        else:
            fit = askap.loc[band]
            amplitude = fit["amplitude"]
        for field in ("i", "v", "first", "last", "blank"):
            amp, score = calculate(d, field, TAU)
            label = {"i": "I", "v": "score"}.get(field, field)
            np.testing.assert_allclose(score[0], fit[label], rtol=2e-8)
            if field == "v":
                np.testing.assert_allclose(amp[0], amplitude, rtol=2e-8)
    d = load("UHF")
    tau = np.arange(30, 400.001, 0.025)
    scores = np.concatenate(
        [calculate(d, "v", block)[1] for block in np.array_split(tau, 62)]
    )
    assert abs(tau[np.argmax(abs(scores))] - TAU) < 1.0e-8
    print(len(scores), "delays, four sets of amplitudes and twenty scores checked")


def check_motion():
    # The complex projection of the two outer quarters can be regenerated from
    # the saved track without reading the full pulse spectra.
    measurements = pd.read_csv(HERE / "motion.csv")
    report = pd.read_csv(HERE / "diagnostic.csv").set_index(["band", "stokes"])
    for key, track in measurements.groupby(["band", "stokes"]):
        z = track.real.to_numpy() + 1j * track.imag.to_numpy()
        initial = z[:16].mean()
        signed = np.real(z[-16:].mean() * np.exp(-1j * np.angle(initial)))
        np.testing.assert_allclose(signed, report.loc[key, "along_early"], atol=1.0e-9)
    print("All eight early to late transfers checked")


if __name__ == "__main__":
    check_tables()
    check_motion()
