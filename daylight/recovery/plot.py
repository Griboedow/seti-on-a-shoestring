"""Show where the two references fall and the effect on all 92 fixed controls."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
COLORS = {10: "#8A579F", 60: "#B84F08", 120: "#007972"}
SYMBOL = {10: "s", 60: "o", 120: "D"}
INK = "#16293B"
LIGHT = "#DEE5EB"


def plot():
    table = pd.read_csv(ROOT / "counts.csv")
    samples = table[table.scale == 1].set_index(["hours", "phase", "days"]).sort_index()
    plt.rcParams.update(
        {
            "font.size": 11,
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
        }
    )
    figure = plt.figure(figsize=(11, 7.2))
    figure.text(
        0.092, 0.935, "A longer dip needs more distant reference images", fontsize=19, weight="bold"
    )
    figure.text(
        0.092,
        0.888,
        "Injected losses at 92 TESS observation times on 16 known variables",
        fontsize=12,
    )
    icons = []
    for gap in (10, 60, 120):
        n = samples.loc[(gap, 0, 2), "usable"]
        icons.append(
            Line2D(
                [],
                [],
                color=COLORS[gap],
                marker=SYMBOL[gap],
                lw=2.3,
                label=f"{gap}–{gap + 10} h  ·  {n} usable",
            )
        )
    figure.legend(
        handles=icons,
        loc="center left",
        bbox_to_anchor=(0.082, 0.822),
        ncol=3,
        frameon=False,
        columnspacing=2.3,
        handlelength=2.4,
    )
    a = figure.add_axes([0.108, 0.567, 0.84, 0.17])
    a.set_title(
        "Six-day example with the test at the end of ingress",
        loc="left",
        weight="bold",
        fontsize=12,
        pad=8,
    )
    for gap, color in COLORS.items():
        for sign in (-1, 1):
            lo, hi = sorted([sign * gap / 24, sign * (gap + 10) / 24])
            a.axvspan(lo, hi, color=color, alpha=0.29, lw=0)
    a.plot([-6, -1.5, 0, 3, 4.5, 6], [1, 1, 0, 0, 1, 1], color=INK, lw=2.6)
    a.axvline(0, color=INK, lw=1, ls="--")
    a.scatter([0], [0], s=46, facecolor="white", edgecolor=INK, lw=2, zorder=3)
    a.text(0.11, 0.58, "Test", fontsize=10, weight="bold")
    a.annotate(
        "Later reference\ninside the dip",
        xy=(2.7, 0.05),
        xytext=(1.68, 0.82),
        ha="center",
        fontsize=10,
        color=COLORS[60],
        weight="bold",
        arrowprops={"arrowstyle": "->", "color": COLORS[60], "lw": 1.1},
    )
    a.set_xlim(-6, 6)
    a.set_ylim(-0.12, 1.15)
    a.set_xticks(np.arange(-6, 7, 1))
    a.set_yticks([0, 1], ["Dimmed", "Normal"])
    a.set_xlabel("Days from the test exposure")
    a.tick_params(length=0, pad=5)
    for i, (phase, name) in enumerate(
        [(0, "Test at the midpoint"), (0.25, "Test at the end of ingress")]
    ):
        ax = figure.add_axes([0.108 + 0.444 * i, 0.115, 0.39, 0.255])
        ax.set_title(name, loc="left", fontsize=12, weight="bold", pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=LIGHT, lw=0.8)
        ax.set_xlim(1.75, 6.45)
        ax.set_ylim(-3, 56)
        ax.set_xticks(range(2, 7))
        ax.set_yticks([0, 10, 20, 30, 40, 50])
        ax.tick_params(length=0, pad=5)
        ax.set_xlabel("Injected duration (days)", labelpad=8)
        if i == 0:
            ax.set_ylabel("Recoveries out of 92", labelpad=10)
        for h in (60, 120, 10):
            data = samples.loc[(h, phase)]
            color = COLORS[h]
            ax.plot(
                data.index,
                data.new,
                marker=SYMBOL[h],
                color=color,
                lw=2.3,
                ms=7 if h == 60 else 5,
                markeredgecolor="white",
                markeredgewidth=0.6,
            )
            for day in {2, 6} | ({4, 5} if h == 60 and phase else set()):
                if h == 10 and day == 6:
                    continue
                value = data.loc[day, "new"]
                offset = 4 if h == 60 and day <= 3 or value == 0 else -12
                if h == 60 and phase and day >= 4:
                    offset = 5 if day >= 5 else -12
                dx = {4: -8, 5: 7}.get(day, 0) if h == 60 and phase else 0
                ax.annotate(
                    f"{value}",
                    (day, value),
                    xytext=(dx, offset),
                    textcoords="offset points",
                    ha="center",
                    color=color,
                    fontsize=10,
                    weight="bold",
                )
    figure.savefig(ROOT / "recovery.png", dpi=165, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    plot()
