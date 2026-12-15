"""Draw measured recovery rates for the paired half-scale injection trials."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INK = "#162E40"
MUTED = "#456172"
GRID = "#DBE4E8"
BLUE = "#265F8E"
GREEN = "#097561"
WARM = "#A94921"


def plot():
    report = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    errors = json.loads((HERE / "key-errors.json").read_text(encoding="utf-8"))
    fig = plt.figure(figsize=(12.4, 5.85), facecolor="white")
    fig.text(
        0.048,
        0.906,
        "How often could we recover a weak response?",
        size=21,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.05,
        0.839,
        "616 paired injections on 77 pulsars   /   Added contrast of half a local noise scale",
        size=12,
        color=MUTED,
    )
    a = fig.add_axes([0.104, 0.225, 0.334, 0.44])
    b = fig.add_axes([0.562, 0.225, 0.382, 0.44])
    fig.text(
        0.05,
        0.73,
        "Longer records and a change of receiver",
        size=13,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.53,
        0.73,
        "What if the two machines disagree?",
        size=13,
        color=INK,
        weight="bold",
    )
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="both", colors=MUTED, length=0, pad=6, labelsize=10)
        ax.set_axisbelow(True)
        ax.set_ylim(0, 100)
        ax.set_yticks(range(0, 101, 25), [f"{i}%" for i in range(0, 101, 25)])
        ax.grid(axis="y", color=GRID, lw=0.9)
    for i, method in enumerate(("replication", "pairs")):
        for j, duration in enumerate(("prefix", "full")):
            trial = next(
                r
                for r in report[method][duration]["individual_recovery"]
                if r["amplitude"] == 0.5 and r["key"] == "linked"
            )
            rate = 100 * trial["detections"] / trial["trials"]
            x = i * 2.45 + j
            a.bar(x, rate, width=0.78, color=(BLUE, GREEN)[i], alpha=(0.63, 1)[j])
            a.text(
                x,
                rate + 2,
                f"{rate:.1f}%",
                ha="center",
                va="bottom",
                color=INK,
                weight="bold",
                size=10,
            )
    a.set_xticks([0, 1, 2.45, 3.45], ["1,024", "Full", "1,024", "Full"])
    for x, label, c in ((0.5, "Original", BLUE), (2.95, "All pairs", GREEN)):
        a.text(
            x, -19, label, color=c, weight="bold", ha="center", va="center", fontsize=11
        )
    x = np.array([100 * r["error_rate"] for r in errors])
    y = np.array([100 * r["passed"] / r["trials"] for r in errors])
    b.set_xlim(-2, 52)
    b.plot(
        x, y, color=WARM, lw=2.3, marker="o", ms=8, mec="white", mew=1, clip_on=False
    )
    for xx, yy, dx in zip(x, y, (0, 3.2, 3.5, 2.6, 0)):
        b.text(
            xx + dx,
            yy + 4,
            f"{yy:.1f}%",
            size=10,
            color=INK,
            ha="center",
            weight="bold",
        )
    b.set_xticks(x, [f"{i:g}%" for i in x])
    b.set_xlabel(
        "Quartets with an inverted key",
        labelpad=8,
        fontsize=11,
        color=WARM,
        weight="bold",
    )
    fig.text(
        0.05,
        0.047,
        "Left  ·  First 1,024 rotations versus full recording.     Right  ·  All pairs, full recording.     Repeated trials share measured backgrounds.",
        size=10,
        color=MUTED,
    )
    fig.savefig(HERE / "recovery.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    plot()
