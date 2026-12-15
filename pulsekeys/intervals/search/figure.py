"""Visualize the gate displacement and predictions on the two excluded contrasts."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#142E43", "#455F70", "#DBE3E9"
TEAL, ORANGE, BLUE = "#02786F", "#BE5829", "#205D90"


def plot():
    raw = np.load(HERE / "neighbor-mean.npy", allow_pickle=False)
    detail = json.loads((HERE / "replica.json").read_text())
    fit = json.loads((HERE / "masked.json").read_text())
    data = np.genfromtxt(HERE / "masked.csv", names=True, delimiter=",")
    delay = detail["difference_ms"]
    width = detail["width_ms"]
    separation = detail["separation_ms"]
    time = (np.arange(len(raw)) - raw.argmax()) * fit["period_s"] * 1000 / len(raw)
    pulse = (raw - np.median(raw)) / (raw.max() - np.median(raw))
    fig = plt.figure(figsize=(12.5, 6.1), facecolor="white")
    fig.text(
        0.045,
        0.913,
        "How a second pulsar can mimic a two-rotation reply",
        size=20,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.045,
        0.845,
        "J1643−4505 field   /   20 May 2019   /   Two rotations of the target take 19.7 ms longer than one of its neighbor.",
        size=11.5,
        color=MUTED,
    )
    fig.text(
        0.045,
        0.728,
        "One pulse moves between the windows",
        size=13,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.54,
        0.728,
        "Predicting the excluded measurements",
        size=13,
        color=INK,
        weight="bold",
    )
    a = fig.add_axes((0.058, 0.222, 0.385, 0.45))
    a.set(xlim=(-17, 42), ylim=(-0.1, 2.77))
    a.spines[:].set_visible(False)
    a.set_yticks([])
    a.set_xticks([-10, 0, 10, 20, 30, 40])
    a.tick_params(axis="x", length=0, pad=6, colors=MUTED)
    a.set_xlabel(
        "Time from the early window center (ms)", size=10.5, color=MUTED, labelpad=9
    )
    for x, label, col in ((0, "Early", TEAL), (separation, "Late", ORANGE)):
        a.axvspan(x - width / 2, x + width / 2, color=col, alpha=0.12, lw=0)
        a.text(x, 2.54, label, ha="center", size=11, weight="bold", color=col)
    for center, base, label in [
        (separation, 1.35, "Start"),
        (separation - delay, 0.04, "+2 turns"),
    ]:
        a.axhline(base, color=GRID, lw=1)
        a.plot(time + center, 0.92 * pulse + base, lw=2.2, color=INK)
        a.text(-16, base + 0.62, label, color=INK, size=10, weight="bold")
    a.annotate(
        "",
        xy=(separation - delay, 1.16),
        xytext=(separation, 1.16),
        arrowprops={"arrowstyle": "->", "lw": 1.55, "color": BLUE},
    )
    a.text(
        separation - delay / 2,
        1.02,
        "19.7 ms",
        color=BLUE,
        ha="center",
        va="top",
        size=10.5,
        weight="bold",
    )
    b = fig.add_axes((0.59, 0.222, 0.37, 0.45))
    b.set(xlim=(-0.19, 0.19), ylim=(-0.235, 0.235))
    b.spines[:].set_visible(False)
    b.tick_params(colors=MUTED, length=0, pad=5)
    b.set_axisbelow(True)
    b.set_xticks(
        [-0.15, -0.075, 0, 0.075, 0.15], ["−0.15", "−0.075", "0", "0.075", "0.15"]
    )
    b.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
    b.grid(color=GRID, linewidth=0.7)
    b.plot([-0.19, 0.19], [-0.19, 0.19], color=MUTED, ls="--", lw=1)
    b.scatter(
        data["post_prediction"],
        data["post"],
        s=12,
        color=TEAL,
        alpha=0.46,
        edgecolor="none",
    )
    b.set_ylabel("Measured contrast", color=MUTED, size=10.5, labelpad=7)
    b.set_xlabel(
        "Predicted contrast, in archive units", color=MUTED, size=10.5, labelpad=9
    )
    b.text(-0.18, 0.212, "832 rotations", color=INK, va="top", size=10, weight="bold")
    b.text(-0.18, 0.167, "r = 0.721", color=TEAL, va="top", size=11, weight="bold")
    fig.text(
        0.045,
        0.049,
        "Left  ·  Measured neighbor profile at an illustrative starting phase.     Right  ·  A model trained outside all four windows explains 52% of the post-pulse variance.",
        color=MUTED,
        size=9.6,
    )
    fig.savefig(HERE / "two-rotations.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    plot()
