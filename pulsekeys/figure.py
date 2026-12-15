"""Draw the per-source validation ranks from the three archived score tables."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#132D3F", "#496576", "#D7E2E6"
COLORS = ("#126783", "#18745F", "#6053A0")
DATA = (
    (
        "Green Bank",
        "Polarization triples",
        "voltages/stars.csv",
        "star",
        "on_p",
        0.00625,
    ),
    (
        "MeerKAT",
        "Polarization triples",
        "handedness/results.csv",
        "name",
        "p_on",
        0.00625,
    ),
    (
        "MeerKAT",
        "Four-pulse response",
        "response/scores.csv",
        "name",
        "shift_p",
        0.0125,
    ),
)


def main():
    fig = plt.figure(figsize=(12, 6), dpi=156, facecolor="white")
    fig.text(
        0.045,
        0.918,
        "How close did any target come to the screening threshold?",
        size=18,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.046,
        0.859,
        "Each dot represents one target. Smaller one-sided p values lie farther to the right.",
        size=11.2,
        color=MUTED,
    )
    for i, (scope, method, file, label, column, budget) in enumerate(DATA):
        with (HERE / file).open() as stream:
            rows = list(csv.DictReader(stream))
        n = len(rows)
        p = np.array([float(r[column]) for r in rows])
        threshold = budget / n
        strongest = int(p.argmin())
        y0 = 0.621 - 0.212 * i
        ax = fig.add_axes([0.267, y0, 0.686, 0.155])
        ax.set_xlim(-0.055, 5.08)
        ax.set_ylim(-1.0, 1.3)
        ax.set_xticks(np.arange(6), ("1", "0.1", "0.01", "0.001", "0.0001", "0.00001"))
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=5, labelsize=10, colors=MUTED, labelbottom=i == 2)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.axvspan(-np.log10(threshold), 5.08, color="#FAECD1", zorder=0)
        ax.axvline(-np.log10(threshold), color="#935614", lw=1.35)
        ax.text(
            -np.log10(threshold) + 0.055,
            0.91,
            "Cutoff",
            color="#875619",
            size=9.6,
            va="center",
        )
        jitter = np.random.default_rng(20261215 + i).uniform(-0.73, 0.26, n)
        jitter[strongest] = -0.12
        ax.scatter(
            -np.log10(p),
            jitter,
            c=COLORS[i],
            s=20,
            alpha=0.66,
            edgecolors="white",
            linewidths=0.3,
        )
        x = -np.log10(p[strongest])
        ax.scatter([x], [-0.12], c=COLORS[i], s=40, edgecolors=INK, linewidths=0.8)
        ax.annotate(
            f"{rows[strongest][label]}   {p[strongest]:.2g}",
            (x, -0.12),
            xytext=(x, 0.91),
            color=INK,
            ha="center",
            va="center",
            fontsize=9.9,
            arrowprops={"arrowstyle": "-", "lw": 0.8, "color": INK},
        )
        fig.text(0.046, y0 + 0.096, method, color=INK, weight="bold", size=11.6)
        fig.text(
            0.046, y0 + 0.046, f"{scope}   /   {n} targets", color=MUTED, size=10.4
        )
    fig.text(
        0.046,
        0.070,
        "The shaded area marks the individual cutoff after correction for the number of sources. Additional checks also apply.",
        size=10,
        color=MUTED,
    )
    fig.text(
        0.046,
        0.031,
        "The two MeerKAT rows use the same census. Vertical separation is for readability only.",
        size=10,
        color=MUTED,
    )
    fig.savefig(HERE / "ranks.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
