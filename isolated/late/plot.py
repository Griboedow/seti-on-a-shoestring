"""Late observations on the frozen clock. No fitted shifts."""

import numpy as np
import pandas as pd
from fetch import ROOT
from matplotlib import patheffects as pe
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

INK = "#142e49"
TEAL = "#00706b"
RED = "#a23b20"
GRAY = "#52697d"
PALE = "#dde7ec"
MAP = LinearSegmentedColormap.from_list(
    "loss", ["#edf2f4", "#b5d4d8", "#39979b", "#0e5262", "#0b3446"]
)
DATES = {89: "17 Feb 2025", 97: "29 Oct 2025", 98: "31 Dec 2025"}


def dots(ax, hour, value, color):
    inside = abs(hour) <= 12
    data = pd.DataFrame({"time": hour[inside], "level": value[inside]})
    bins = data.groupby(np.floor((data.time + 12) * 3)).mean()
    ax.axvspan(-2, 2, facecolor="#fbdeb9", alpha=0.72, zorder=0)
    ax.plot(bins.time, bins.level, color=color, linewidth=0.8, zorder=3)
    ax.scatter(
        bins.time, bins.level, color=color, s=8, zorder=4, edgecolors="white", linewidths=0.2
    )
    ax.set_xlim(-12, 12)
    ax.set_xticks([-12, -8, -4, 0, 4, 8, 12])
    ax.grid(axis="y", color=PALE, linewidth=0.6, zorder=1)
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both", colors=GRAY, labelsize=8.6, length=0, pad=4)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))


def draw():
    a = pd.read_csv(ROOT / "predictions.csv")
    f = pd.read_csv(ROOT / "files.csv").merge(
        a[["sector", "passed", "sky", "level_limit"]], on="sector"
    )
    fig = plt.figure(figsize=(11.2, 8.35))
    layout = fig.add_gridspec(
        3,
        3,
        width_ratios=[2.5, 1.65, 1.0],
        hspace=0.45,
        wspace=0.24,
        top=0.78,
        bottom=0.15,
        left=0.08,
        right=0.96,
    )
    fig.text(
        0.045,
        0.94,
        "Three later tests of the 63.35-day prediction",
        color=INK,
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.045,
        0.9,
        "TIC 375033106   /   Orange marks the fixed four-hour window. Only sector 98 also passed the sky cuts.",
        color=INK,
        fontsize=11,
    )
    first = []
    with np.load(ROOT / "measurements.npz", allow_pickle=False) as archive:
        for i, z in enumerate(f.itertuples()):
            p = f"s{z.sector}_"
            data = {k[len(p) :]: archive[k] for k in archive.files if k.startswith(p)}
            ok = (data["quality"] == 0) & data["valid"] & np.isfinite(data["bjd"])
            time = (data["bjd"][ok] - z.center) * 24
            flux = data["values"][:, 2].astype(float)
            left, right = (time >= -12) & (time <= -4), (time >= 4) & (time <= 12)
            base = (flux[left].mean() + flux[right].mean()) / 2
            ax, sky, stamp = [fig.add_subplot(layout[i, j]) for j in range(3)]
            if i == 0:
                first = [ax, sky, stamp]
            dots(ax, time, flux - base, TEAL)
            ax.axhline(0, color=GRAY, lw=0.8, ls="--", zorder=2)
            ax.set_ylim(-15.0, 8.5)
            ax.text(
                0,
                1.035,
                f"Sector {z.sector}   /   {DATES[z.sector]}",
                color=INK,
                weight="bold",
                size=10,
                transform=ax.transAxes,
            )
            color = TEAL if z.passed else RED
            label = "Strict match" if z.passed else "Sky above limit"
            ax.text(
                1,
                1.035,
                label,
                ha="right",
                color=color,
                size=9.5,
                weight="bold",
                transform=ax.transAxes,
            )
            dots(sky, time, data["sky"], GRAY)
            sky.axhline(z.level_limit, color=RED, ls="--", lw=1, zorder=2)
            sky.margins(y=0.1)
            sky.text(
                0.5,
                1.035,
                f"Median {z.sky:.2f}   /   limit {z.level_limit:.2f}",
                size=9.5,
                ha="center",
                color=color,
                transform=sky.transAxes,
            )
            if i < 2:
                for q in (ax, sky):
                    q.tick_params(labelbottom=False)
            else:
                for q in (ax, sky):
                    q.set_xlabel("Hours from prediction", size=9, color=INK, labelpad=7)
            stack = data["stacks"][data["slots"] == 0][0]
            y, x = np.indices((13, 13))
            radius = np.hypot(x - z.x, y - z.y)
            ring = (radius > 3) & (radius <= 5.9)
            D = np.stack([np.ones_like(x), x, y], axis=-1)
            image = stack - D @ np.linalg.lstsq(D[ring], stack[ring], rcond=None)[0]
            stamp.imshow(
                np.ma.masked_where(radius > 2.4, image),
                origin="lower",
                cmap=MAP,
                vmin=-0.10,
                vmax=2.7,
                interpolation="nearest",
            )
            stamp.plot(
                z.x,
                z.y,
                marker="+",
                color="white",
                ms=9,
                mew=1.6,
                path_effects=[pe.withStroke(linewidth=2.5, foreground=INK)],
            )
            stamp.plot(
                z.other_x,
                z.other_y,
                marker="o",
                mfc="none",
                mec="#dc4f18",
                ms=7.5,
                mew=1.6,
                path_effects=[pe.withStroke(linewidth=2.8, foreground="white")],
            )
            stamp.set_xlim(z.x - 2.55, z.x + 2.55)
            stamp.set_ylim(z.y - 2.55, z.y + 2.55)
            stamp.axis("off")
    for ax, title in zip(
        first, ["Flux change (electrons/s)", "Sky (electrons/s/pixel)", "Missing light"]
    ):
        fig.text(
            (ax.get_position().x0 + ax.get_position().x1) / 2,
            0.835,
            title,
            color=INK,
            weight="bold",
            ha="center",
            size=11,
        )
    fig.text(
        0.045,
        0.052,
        "20-minute display bins. Each test uses all 72 exposures in the box. Dark pixels lost more light.",
        size=9.5,
        color=GRAY,
    )
    fig.text(0.82, 0.084, "+  Target", color=INK, weight="bold", size=9.5)
    fig.text(0.82, 0.052, "○  TIC 375033107", color=RED, weight="bold", size=9.5)
    fig.savefig(ROOT / "late.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    draw()
