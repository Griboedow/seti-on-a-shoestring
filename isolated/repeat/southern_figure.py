"""Show the missing middle transit and alternating predicted times."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from southern import EPOCH, PERIOD, ROOT, T16_EPOCH, T16_PERIOD, T16_WIDTH, TIC, load

DARK = "#162F42"
DIM = "#455E70"
GRID = "#E4E9ED"
EVEN = "#087471"
ODD = "#BC561C"
PRIMARY = "#654C9B"


def axes_style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, linewidth=0.9)
    ax.tick_params(length=0, pad=6, colors=DIM)
    for edge in ax.spines.values():
        edge.set_visible(False)


def top(ax):
    g = load("train").query("sector==8")
    raw = pd.read_csv(ROOT / "train.csv.gz")
    t = raw.loc[(raw.sector == 8) & (raw.tic == TIC), "bjd"].to_numpy()
    a, b, c = T16_EPOCH + np.arange(3) * T16_PERIOD
    primary = EPOCH + 2 * PERIOD
    gap1, gap2 = t[t < b].max(), t[t > b].min()
    ax.axvspan(gap1, gap2, color="#E4E9ED", lw=0)
    ax.scatter(g.bjd, g.large_loss, s=6, color="#7791A3", alpha=0.65, lw=0)
    for time, color in [(a, EVEN), (b, ODD), (c, EVEN), (primary, PRIMARY)]:
        ax.axvline(time, color=color, ls="--", lw=1.3, alpha=0.9)
        q = g.loc[abs(g.bjd - time) <= T16_WIDTH / 2]
        ax.scatter(q.bjd, q.large_loss, s=27, ec="white", fc=color, zorder=4, lw=0.5)
    for x, y, label, color, align in [
        (a, 19, "Cycle 0", EVEN, "center"),
        (c, 19, "Cycle 2", EVEN, "center"),
        (b - 0.4, 22, "Cycle 1\nNo data", ODD, "right"),
        (primary + 0.45, 25, "Other phase\n21.50-day fit", PRIMARY, "left"),
    ]:
        ax.text(
            x,
            y,
            label,
            color=color,
            ha=align,
            va="center",
            fontsize=10.4,
            fontweight="bold",
            bbox={"fc": "white", "ec": "none", "pad": 0.3},
        )
    ax.set_xlim(1517, 1542.5)
    ax.set_ylim(-9, 33)
    ax.set_xticks(np.arange(1518, 1543, 3))
    ax.set_ylabel("Light lost (electrons/s)")
    ax.set_xlabel("Barycentric date (BJD TDB − 2,457,000)")
    ax.set_title("TIC 150322222 in TESS sector 8", loc="left", pad=10)


def bottom(ax):
    rows = pd.read_csv(ROOT / "alias_windows.csv")
    x = rows[(rows.clock == "T16") & ~rows.widened & (rows.hours > 6)].copy()
    x["strength"] = x[["small", "large"]].min(axis=1)
    lo, hi = x.cycle.min() - 0.65, x.cycle.max() + 0.65
    split = x.loc[x.split == "test", "cycle"].min() - 0.5
    ax.axvspan(split, hi, fc="#EEF3F9", lw=0)
    ax.axhline(0, color=DIM, lw=0.8)
    ax.axhline(3, color=DIM, lw=1, ls="--")
    for parity, color, label in [(0, EVEN, "Even cycles"), (1, ODD, "Odd cycles")]:
        d = x[(x.cycle % 2 == parity) & (x.n >= 2)]
        ax.vlines(d.cycle, 0, d.strength, color=color, alpha=0.8, lw=1.5)
        ax.scatter(d.cycle, d.strength, c=color, s=38, label=label, zorder=3)
    absent = np.setdiff1d(np.arange(x.cycle.min(), x.cycle.max() + 1), x.loc[x.n >= 2, "cycle"])
    ax.scatter(
        absent, np.full(len(absent), -3.7), c=DIM, s=32, marker="x", label="No usable window"
    )
    ax.set_xlim(lo, hi)
    ax.set_ylim(-4.8, 11)
    ax.set_yticks([-3, 0, 3, 6, 9])
    ax.set_xticks(np.arange(x.cycle.min() + x.cycle.min() % 2, x.cycle.max() + 1, 2))
    ax.text(
        (split + hi) / 2,
        9.6,
        "Reserved sectors",
        fontsize=10.4,
        color=DIM,
        ha="center",
        va="center",
    )
    ax.set_xlabel("Cycle at the published 10.7519-day period")
    ax.set_ylabel("Weaker aperture score")
    ax.set_title("Only even cycles reach the threshold of 3", loc="left", pad=37)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.005),
        frameon=False,
        ncol=3,
        fontsize=10,
        handletextpad=0.2,
        columnspacing=1.5,
        borderaxespad=0,
    )


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.titleweight": "bold",
            "axes.labelcolor": DARK,
            "text.color": DARK,
            "axes.labelpad": 8,
        }
    )
    fig, (first, second) = plt.subplots(2, 1, figsize=(10.8, 7.2))
    fig.subplots_adjust(left=0.11, right=0.976, top=0.926, bottom=0.11, hspace=0.74)
    for ax in (first, second):
        axes_style(ax)
    top(first)
    bottom(second)
    fig.savefig(ROOT / "southern.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
