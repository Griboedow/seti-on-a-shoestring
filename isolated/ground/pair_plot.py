"""The off-phase visit. Identical pixel and brightness scales on every stamp."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import PowerNorm

ROOT = Path(__file__).resolve().parent
BLUE, ORANGE, TEAL = "#153956", "#b84919", "#007970"


def draw():
    d = pd.read_csv(ROOT / "pair.csv")
    raw = np.load(ROOT / "pair.npz")
    fig = plt.figure(figsize=(11.2, 5.75))
    gs = fig.add_gridspec(
        2,
        5,
        width_ratios=[1, 1, 1, 0.12, 2.1],
        wspace=0.1,
        hspace=0.24,
        left=0.025,
        right=0.98,
        bottom=0.15,
        top=0.81,
    )
    fig.text(
        0.028,
        0.924,
        "A distorted image divides the target into two fitted sources",
        fontsize=16,
        weight=700,
        color=BLUE,
    )
    fig.text(
        0.028, 0.87, "ZTF r    /    TIC 256299188    /    August 2021", fontsize=11, color=BLUE
    )
    for i, rec in enumerate(d.itertuples()):
        col = i // 2
        ax = fig.add_subplot(gs[i % 2, col])
        v = (raw["images"][i] - rec.sky) * 10 ** (0.4 * (26 - rec.zp))
        ax.imshow(
            v,
            cmap="magma",
            origin="lower",
            norm=PowerNorm(0.52, vmin=0, vmax=14000),
            interpolation="nearest",
        )
        ax.add_patch(plt.Circle((rec.x, rec.y), 6, fill=False, color="#94efed", lw=0.8))
        y, x = np.where(raw["masks"][i] & 2048)
        ax.scatter(x, y, marker="+", s=56, color="white", linewidths=1.2)
        ax.set_xlim(6.5, 23.5)
        ax.set_ylim(6.5, 23.5)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.text(0.05, 0.05, str(rec.expid), transform=ax.transAxes, color="white", fontsize=8)
        if i % 2 == 0:
            ax.set_title(
                ["22 Aug", "24 Aug", "25 Aug"][col],
                loc="center",
                color=ORANGE if col == 1 else BLUE,
                weight=700,
                fontsize=11,
            )
    ax = fig.add_subplot(gs[:, 4])
    for key, col, marker, text in [
        ("psf_ratio", ORANGE, "s", "Catalog light curve"),
        ("f3_ratio", BLUE, "^", "3 pixel radius"),
        ("f6_ratio", TEAL, "o", "6 pixel radius"),
    ]:
        ax.plot(
            np.arange(6),
            d[key] * 100,
            mec="white",
            color=col,
            marker=marker,
            lw=1.5,
            ms=8,
            label=text,
        )
    ax.axvspan(1.62, 3.38, color="#f2e7dc", zorder=-2)
    ax.set_ylim(40, 108)
    ax.set_yticks([40, 50, 60, 70, 80, 90, 100])
    ax.set_xlim(-0.4, 5.4)
    ax.set_xticks([0.5, 2.5, 4.5], ["22 Aug", "24 Aug", "25 Aug"])
    ax.grid(axis="y", color="#d9e1eb", lw=0.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Flux relative to baseline (%)", fontsize=11, weight=700, color=BLUE)
    fig.legend(loc="upper right", bbox_to_anchor=(0.99, 0.91), ncol=3, frameon=False, fontsize=9)
    fig.text(
        0.028,
        0.072,
        "Each cross marks a fitted source. The circle encloses a 6-pixel radius. All images share a scale.",
        color=BLUE,
        fontsize=10,
    )
    fig.text(
        0.028,
        0.034,
        "Light curves use the object median. Apertures use the median of four comparison exposures. Visits are spaced evenly for display.",
        color=BLUE,
        fontsize=9,
    )
    fig.savefig(ROOT / "pair.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    draw()
