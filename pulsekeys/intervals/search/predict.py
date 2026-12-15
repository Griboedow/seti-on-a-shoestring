"""Predict the selected post-pulse contrast using a separate phase window and time half."""

import csv
import json

import numpy as np
from model import contrasts, signed_test
from survey import DATA, HERE, controls, intensities, store, table

TARGET = "J1643-4505"
REFERENCE_PERIOD = 0.455060
HARMONICS = 16


def design(time, frequency):
    angles = 2 * np.pi * frequency * time[:, None] * np.arange(1, HARMONICS + 1)
    return np.column_stack((np.ones(len(time)), np.cos(angles), np.sin(angles)))


def train(t, pre):
    grid = 1 / REFERENCE_PERIOD + np.linspace(-0.0005, 0.0005, 201)
    best = None
    for f in grid:
        x = design(t, f)
        coeff = np.linalg.lstsq(x, pre, rcond=None)[0]
        loss = float(np.sum((pre - x @ coeff) ** 2))
        if best is None or loss < best[0]:
            best = (loss, float(f), coeff)
    return best[1:]


def metrics(post, prediction):
    residual = post - prediction
    return {
        "correlation": float(np.corrcoef(post, prediction)[0, 1]),
        "variance_removed": float(1 - residual.var() / post.var()),
        "r2": float(1 - (residual**2).sum() / np.sum((post - post.mean()) ** 2)),
        "original": signed_test(contrasts(post)),
        "predicted": signed_test(contrasts(prediction)),
        "residual": signed_test(contrasts(residual)),
    }


def predict():
    with (DATA / "gates.csv").open(newline="", encoding="utf-8") as f:
        gates = next(r for r in csv.DictReader(f) if r["name"] == TARGET)
    post = intensities(DATA / "windows.npz")[TARGET]
    pre = controls()[TARGET]
    n = len(post) // 32 * 32
    assert n == 832 and len(pre) == len(post)
    post, pre = post[:n], pre[:n]
    period = float(gates["period_s"])
    delta = int(gates["early_start"]) - int(gates["control_start"])
    assert delta == 395 and int(gates["late_start"]) - int(gates["early_start"]) == 96
    times = np.arange(n) * period
    lag = period * delta / 1024
    indices = np.arange(n)
    predicted = np.zeros(n)
    sham = np.zeros(n)
    halves = []
    for test in (indices[: n // 2], indices[n // 2 :]):
        fit = np.setdiff1d(indices, test)
        frequency, coeff = train(times[fit], pre[fit])
        predicted[test] = design(times[test] + lag, frequency) @ coeff
        sham[test] = design(times[test], frequency) @ coeff
        halves.append(
            {
                "begin": int(test[0]),
                "end": int(test[-1] + 1),
                "frequency_Hz": frequency,
                "period_s": 1 / frequency,
                "target": metrics(post[test], predicted[test]),
                "unshifted": metrics(post[test], sham[test]),
            }
        )
    rows = [
        {
            "rotation": i,
            "pre": u,
            "post": v,
            "predicted": w,
            "unshifted": z,
            "residual": v - w,
        }
        for i, (u, v, w, z) in enumerate(zip(pre, post, predicted, sham))
    ]
    report = {
        "name": TARGET,
        "period_s": period,
        "window_delay_s": lag,
        "halves": halves,
        "joined": metrics(post, predicted),
        "unshifted": metrics(post, sham),
    }
    return rows, report


if __name__ == "__main__":
    rows, report = predict()
    table(HERE / "predictions.csv", rows)
    store(HERE / "prediction.json", report)
    for result in report["halves"]:
        print(
            result["frequency_Hz"],
            result["period_s"],
            result["target"]["correlation"],
            result["target"]["variance_removed"],
        )
    print(json.dumps(report["joined"], indent=2))
    print(report["unshifted"]["correlation"])
