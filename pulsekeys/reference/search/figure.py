"""Plot measured detection and decoding rates for injected reference doublets."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#152E40", "#476276", "#D7E2EA"
GREEN, BLUE, ORANGE = "#087967", "#285E96", "#B65422"


def axes(fig, left):
    ax = fig.add_axes((left, 0.26, 0.36, 0.41))
    ax.set_axisbelow(True)
    ax.set_ylim(0, 105)
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.9)
    ax.tick_params(axis="both", colors=MUTED, labelsize=10, length=0, pad=6)
    ax.set_yticks(range(0, 101, 25), [f"{i}%" for i in range(0, 101, 25)])
    return ax


def plot():
    records = json.loads((HERE / "recovery.json").read_text(encoding="utf-8"))
    trials = [r for r in records if r["kind"] == "linked"]
    fig = plt.figure(figsize=(12.7, 6), facecolor="white")
    fig.text(
        0.046,
        0.917,
        "Can the receiver read a bit without knowing the key?",
        fontsize=20,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.047,
        0.852,
        "Synthetic doublets on 64 measured pulsar backgrounds    /    256 messages per amplitude",
        fontsize=12,
        color=MUTED,
    )
    a, b = axes(fig, 0.097), axes(fig, 0.574)
    fig.text(
        0.047,
        0.756,
        "Finding a message in an unmarked stream",
        color=INK,
        size=13,
        weight="bold",
    )
    fig.text(
        0.53,
        0.756,
        "Reading bits when timing is known",
        color=INK,
        size=13,
        weight="bold",
    )
    x = np.arange(len(trials))
    for delta, field, color, label in (
        (-0.19, "clock", BLUE, "Exact timing"),
        (0.19, "passed", ORANGE, "Full detection test"),
    ):
        vals = [100 * r[field] / r["trials"] for r in trials]
        a.bar(x + delta, vals, width=0.33, color=color, label=label)
        for i, v in enumerate(vals):
            a.text(
                i + delta,
                v + 1.8,
                f"{v:.1f}%",
                ha="center",
                va="bottom",
                color=INK,
                size=9,
                weight="bold",
            )
    a.set_xticks(x, [f"{r['level']:g}×" for r in trials])
    a.set_xlabel(
        "Amplitude relative to the local noise scale",
        color=MUTED,
        labelpad=9,
        fontsize=11,
    )
    case = next(r for r in trials if r["level"] == 1.0)
    rate = case["accuracy"]
    b.set_ylim(41, 104)
    b.set_yticks([50, 60, 70, 80, 90, 100], [f"{i}%" for i in range(50, 101, 10)])
    b.set_xlim(-2, 52)
    errors = [0, 12.5, 25, 50]
    local = [100 * rate[k] for k in ("local_0", "local_125", "local_250", "local_500")]
    shared = 100 * rate["reference"]
    b.plot(errors, local, "-o", lw=2.4, ms=7, color=BLUE, label="Local key")
    b.plot(errors, [shared] * 4, lw=2.5, color=GREEN, label="Sent reference")
    b.text(
        49,
        shared + 2.4,
        f"{shared:.1f}%",
        ha="right",
        fontsize=10,
        color=GREEN,
        weight="bold",
    )
    b.text(
        49,
        local[-1] - 5.4,
        f"{local[-1]:.1f}%",
        ha="right",
        fontsize=10,
        color=BLUE,
        weight="bold",
    )
    b.set_xticks(errors, [f"{e:g}%" for e in errors])
    b.set_xlabel(
        "Local key disagreement at 1× amplitude", color=MUTED, labelpad=9, fontsize=11
    )
    for ax in (a, b):
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.245),
            frameon=False,
            ncol=2,
            labelcolor=INK,
            fontsize=10,
            columnspacing=1.6,
        )
    fig.text(
        0.047,
        0.043,
        "The reference receiver ignores the local key. Its flat line is expected. Both receivers still need reliable timing and a readable signal.",
        color=MUTED,
        fontsize=10,
    )
    fig.savefig(HERE / "recovery.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    plot()
