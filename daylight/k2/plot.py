"""Show the moving image and distinguish sensitivity from simultaneous coverage."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parent
BLUE = "#1a3e59"
TEAL = "#007969"
ORANGE = "#b84f1d"
GRAY = "#dce6ee"


def boundary(ax, mask):
    h, w = mask.shape
    for y, x in zip(*np.where(mask)):
        for dy, dx in [(-1, 0), (1, 0), (0, 1), (0, -1)]:
            if 0 <= x + dx < w and 0 <= y + dy < h and mask[y + dy, x + dx]:
                continue
            ax.plot(
                [x + 0.5 * dx - 0.5 * dy, x + 0.5 * dx + 0.5 * dy],
                [y + 0.5 * dy + 0.5 * dx, y + 0.5 * dy - 0.5 * dx],
                lw=1.5,
                color="#151921",
                solid_capstyle="projecting",
            )


def draw():
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": BLUE,
            "axes.labelcolor": BLUE,
            "xtick.color": BLUE,
            "ytick.color": BLUE,
            "axes.edgecolor": "#718293",
        }
    )
    fig = plt.figure(figsize=(11.8, 7.2))
    gs = fig.add_gridspec(
        2,
        2,
        width_ratios=[1.43, 1],
        height_ratios=[1.35, 1],
        hspace=0.66,
        wspace=0.31,
        top=0.85,
        left=0.083,
        right=0.942,
        bottom=0.115,
    )
    fig.text(0.078, 0.936, "K2 lost light at the edge of its aperture", weight=700, fontsize=18)
    fig.text(
        0.078,
        0.896,
        "EPIC 212464553     /     Campaign 17     /     204 stars in the multi-day test",
        fontsize=11,
    )
    a = fig.add_subplot(gs[0, 0])
    d = pd.read_csv(ROOT / "profile.csv")
    x = d.start + 0.125 - 3360.25
    a.axvspan(0, 2, color="#efe4d9")
    a.text(1, 20, "2-day box", ha="center", color=ORANGE, fontsize=9)
    for col, name, color in [
        ("pixels_2", "All 55 pixels", TEAL),
        ("pixels_0", "Mission aperture", BLUE),
        ("ring", "Outer 45 pixels", ORANGE),
    ]:
        a.plot(x, d[col] / 1000, color=color, marker="o", ms=3, lw=1.55, label=name)
    a.set_xlim(-3, 5)
    a.set_ylim(0, 47)
    a.set_xlabel("Days from BJD 2458193.25")
    a.set_ylabel("Rate (thousand electrons / s)")
    a.legend(
        loc="lower center",
        ncol=3,
        fontsize=8.5,
        handletextpad=0.4,
        columnspacing=1.2,
        frameon=False,
    )
    a.grid(axis="y", color=GRAY, lw=0.6)
    a.set_axisbelow(True)
    a.spines[["top", "right"]].set_visible(False)
    a.set_title("Six-hour medians", loc="left", weight=700, fontsize=11, color=BLUE)
    m = pd.read_csv(ROOT / "map.csv")
    b = fig.add_subplot(gs[0, 1])
    cmap = LinearSegmentedColormap.from_list("rate", [ORANGE, "#f9fafb", TEAL])
    im = b.imshow(
        m.change.values.reshape(8, 10) / 1000,
        origin="lower",
        vmin=-5,
        vmax=5,
        cmap=cmap,
        interpolation="nearest",
    )
    boundary(b, m.mission.values.reshape(8, 10))
    b.text(4, 4, "+", ha="center", va="center", color="white", weight=700, fontsize=14)
    b.text(5, 4, "−", ha="center", va="center", color="white", weight=700, fontsize=14)
    b.set_xticks([])
    b.set_yticks([])
    b.set_title("Mean change per pixel", loc="left", weight=700, fontsize=11, color=BLUE)
    b.set_xlabel("Black outline marks mission aperture", fontsize=9)
    bar = fig.colorbar(im, ax=b, fraction=0.048, pad=0.035, aspect=15)
    bar.set_label("Thousand electrons / s", fontsize=9)
    bar.set_ticks([-5, 0, 5])
    c = fig.add_subplot(gs[1, 0])
    r = pd.read_csv(ROOT / "recovery.csv")
    test = r[r.depth == 0.1]
    y = np.arange(3)
    for dy, col, color, label in [
        (-0.16, "provisional", BLUE, "Any ground visit"),
        (0.16, "strong", TEAL, "Two nights"),
    ]:
        v = test[col].values / test.possible.values * 100
        c.barh(y + dy, v, 0.28, color=color, label=label)
        for k, value in enumerate(v):
            c.text(
                value + 1, k + dy, f"{value:.1f}%", ha="left", va="center", fontsize=9, color=color
            )
    c.set_title(
        "10% losses recovered over all starts", fontsize=11, color=BLUE, weight=700, loc="left"
    )
    c.set_yticks(y, ["2 days", "3 days", "5 days"])
    c.set_xlim(0, 60)
    c.invert_yaxis()
    c.set_xlabel("Recovery (%)")
    c.legend(loc="upper right", fontsize=9, frameon=False)
    c.spines[["top", "right", "left"]].set_visible(False)
    c.tick_params(axis="y", length=0)
    e = fig.add_subplot(gs[1, 1])
    cells = (r[r.depth > 0].strong / r[r.depth > 0].two_nights).values.reshape(3, 4)
    e.imshow(
        cells,
        cmap=LinearSegmentedColormap.from_list("rate2", ["#eef3f6", TEAL]),
        vmin=0,
        vmax=1,
        aspect="auto",
    )
    for i, j in np.ndindex(cells.shape):
        e.text(
            j,
            i,
            f"{100 * cells[i, j]:.1f}%",
            ha="center",
            va="center",
            color="white" if cells[i, j] > 0.6 else BLUE,
            weight=700,
            fontsize=9.5,
        )
    e.set_xticks(range(4), ["3%", "5%", "10%", "30%"])
    e.set_yticks(range(3), ["2 days", "3 days", "5 days"])
    e.set_xlabel("Injected loss")
    e.set_title(
        "Recovery given two nights of coverage", color=BLUE, fontsize=11, weight=700, loc="left"
    )
    e.spines[:].set_visible(False)
    e.tick_params(length=0, pad=6)
    fig.text(
        0.082,
        0.017,
        "Palomar coverage limits joint recovery. Adjacent starts overlap and share data.",
        fontsize=9,
    )
    fig.savefig(ROOT / "edge.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    draw()
