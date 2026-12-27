"""Show the paired success counts without interpolating between trial durations."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
BLUE, INK, TEAL, GRID = ("#18638d", "#142c47", "#08765e", "#d8e2eb")


def run():
    data = pd.read_csv(ROOT / "duration_counts.csv").query("width>0")
    fig, axes = plt.subplots(2, 1, figsize=(11.6, 7.6))
    fig.subplots_adjust(left=0.095, right=0.973, top=0.715, bottom=0.158, hspace=0.6)
    fig.text(
        0.05,
        0.926,
        "When do the reference frames hide an eclipse?",
        color=INK,
        weight="bold",
        size=19,
    )
    fig.text(
        0.051,
        0.865,
        "Each test adds a single artificial eclipse to the same 92 control times. The reference frames can dim too.",
        color=INK,
        size=11.2,
    )
    fig.legend(
        handles=[
            Patch(facecolor=BLUE, label="Nearby frames"),
            Patch(facecolor=TEAL, label="Frames 10–20 hours away"),
        ],
        loc="upper left",
        bbox_to_anchor=(0.041, 0.844),
        ncol=2,
        frameon=False,
        labelcolor=INK,
        fontsize=10.4,
    )
    for ax, phase, title in zip(
        axes,
        (0, 0.25),
        ("The predicted time is at mid-eclipse", "The predicted time is at the end of ingress"),
        strict=True,
    ):
        d = data[data.phase == phase].sort_values("width")
        x = np.arange(len(d))
        ax.set_title(title, loc="left", size=11, color=INK, pad=10, weight="bold")
        ax.set_ylim(0, 104)
        ax.set_yticks([0, 23, 46, 69, 92])
        ax.set_xticks(x, [f"{int(t)} h" for t in d.width])
        ax.set_xlim(-0.58, len(x) - 0.42)
        for k, offset, color in [("short", -0.19, BLUE), ("long", 0.19, TEAL)]:
            obj = ax.bar(x + offset, d[k], width=0.34, color=color)
            ax.bar_label(obj, fontsize=9, padding=2, color=INK)
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=5, labelcolor=INK)
        for side in ax.spines.values():
            side.set_visible(False)
    fig.text(
        0.026,
        0.44,
        "Recoveries out of 92",
        rotation=90,
        color=INK,
        ha="center",
        va="center",
        size=11,
    )
    fig.text(0.54, 0.075, "Total simulated duration", ha="center", size=11, color=INK)
    fig.text(
        0.051,
        0.021,
        "A hit needs two flux tests, a centered loss and a quiet field. The model uses the Gaia depth at each of 16 known variables.",
        size=9.4,
        color=INK,
    )
    fig.savefig(ROOT / "durations.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
