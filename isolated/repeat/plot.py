"""Show all four fixed ephemerides on reserved sectors only."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from series import standardize

ROOT = Path(__file__).resolve().parent
BLUE, INK, RED, TEAL, GRID = ("#18638d", "#142c47", "#b6401f", "#08765e", "#d8e2eb")


def run():
    data = standardize(pd.read_csv(ROOT / "test.csv.gz"))
    ranks = pd.read_csv(ROOT / "validation.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.6))
    fig.subplots_adjust(left=0.09, right=0.96, bottom=0.18, top=0.76, hspace=0.61, wspace=0.22)
    fig.text(
        0.056, 0.92, "Four eclipse predictions on reserved data", color=INK, weight="bold", size=19
    )
    fig.text(
        0.057,
        0.866,
        "Each panel uses the last three test sectors for one star. The original Gaia sector is excluded.",
        color=INK,
        size=11,
    )
    for ax, r in zip(axes.flat, ranks[ranks.sign == 1].itertuples(), strict=True):
        g = data[data.tic == r.tic]
        dt = 24 * ((g.bjd - r.epoch + 0.5 * r.period) % r.period - 0.5 * r.period)
        pick = abs(dt) < 10
        x = dt[pick]
        y = g.large_loss[pick]
        col = TEAL if r.passed else RED
        ax.axvspan(-12 * r.width, 12 * r.width, color=col, alpha=0.105, lw=0)
        ax.axhline(0, color=INK, lw=0.8, alpha=0.5)
        ax.scatter(x, y, s=12, alpha=0.46, color=BLUE, edgecolors="none")
        binned = y.groupby(np.floor(x)).median()
        ax.plot(binned.index + 0.5, binned, "o-", color=INK, markersize=3.4, lw=1.65)
        ax.set_xlim(-10, 10)
        ax.set_xticks(np.arange(-10, 11, 5))
        ax.invert_yaxis()
        ax.text(
            0, 1.195, f"TIC {int(r.tic)}", transform=ax.transAxes, color=INK, weight="bold", size=12
        )
        ax.text(
            1, 1.195, f"{r.period:.4f} days", ha="right", transform=ax.transAxes, color=INK, size=10
        )
        rank = (
            f"{round(r.upper * r.translations)} of {r.translations} shifts as strong"
            if np.isfinite(r.upper)
            else "only one conjunction"
        )
        ax.text(
            0,
            1.045,
            f"{r.supported}/{r.conjunctions} supported   ·   {rank}",
            transform=ax.transAxes,
            size=10,
            color=col,
        )
        ax.tick_params(length=0, color=GRID, labelcolor=INK, pad=5)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.set_axisbelow(True)
    fig.text(
        0.023,
        0.51,
        "Missing light   (e⁻/s)",
        ha="center",
        va="center",
        rotation=90,
        color=INK,
        size=11,
    )
    fig.text(0.52, 0.097, "Hours from predicted midpoint", ha="center", color=INK, size=11)
    fig.text(
        0.055,
        0.032,
        "Shaded intervals show the fixed durations. Points are two-pixel aperture measurements. The line joins hourly medians.",
        size=9.6,
        color=INK,
    )
    fig.savefig(ROOT / "reserved.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
