"""Plot the measured counts and independent fit in the same flux units."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
INK = "#172F42"
MUTED = "#496477"
GROUND = "#B44A19"
SPACE = "#006F74"
UP = "#61738C"
GRID = "#DFE7EA"


def read(name):
    return pd.read_csv(ROOT / f"{name}.csv")


def setup(axis):
    axis.set_axisbelow(True)
    for p in axis.spines.values():
        p.set_visible(False)
    axis.tick_params(length=0, pad=6, colors=MUTED)
    axis.grid(axis="y", color=GRID, linewidth=1)


def panels(ax, anchors):
    observations = read("validation")
    hits = anchors.merge(observations, on="rank", suffixes=("_ground", "_space"), how="left")
    ok = hits[hits.ok.eq(True)].copy()
    n = len(hits)
    losses = 100 * hits.loss
    ax.axhline(0, color=MUTED, lw=1)
    ax.scatter(hits["rank"], losses, s=45, color=GROUND, label="ZTF loss", zorder=4)
    ax.scatter(
        hits["rank"],
        0.35 * losses,
        s=80,
        marker="_",
        lw=2,
        color=GROUND,
        label="35% depth requirement",
        zorder=4,
    )
    ax.errorbar(
        ok["rank"],
        ok.depth * 100,
        yerr=100 * ok.err / ok.normal,
        fmt="o",
        ms=5.5,
        capsize=3,
        color=SPACE,
        elinewidth=1.6,
        label="TESS fit ± 1 working error",
        zorder=4,
    )
    for _, row in hits[~hits.ok.eq(True)].iterrows():
        ax.axvspan(row["rank"] - 0.35, row["rank"] + 0.35, color="#EDF1F4", zorder=0)
    ax.set_xticks(np.arange(1, n + 1))
    ax.set_xlim(0.4, n + 0.6)
    ax.set_ylabel("Loss of light (%)")
    ax.set_xlabel("Prediction rank from ground data")
    ax.set_title("The same sky positions and times in TESS", loc="left", pad=45)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.005),
        frameon=False,
        ncol=3,
        fontsize=10,
        handletextpad=0.38,
        columnspacing=1.8,
        borderaxespad=0,
    )
    if len(ok) < len(hits):
        ax.text(
            1.0,
            1.035,
            "Gray marks unsupported fits",
            transform=ax.transAxes,
            color=MUTED,
            ha="right",
            va="center",
            fontsize=9.5,
        )


def quality(ax):
    q = read("queue")
    z = read("crossings").merge(q[["field", "rcid"]].assign(q=q.index)).merge(read("exposures"))
    counts = z.groupby("fwhm_ok")[["support", "single", "mirror_single"]].sum()
    for delta, key, color, name in [
        (-0.16, "single", GROUND, "Dips"),
        (0.16, "mirror_single", UP, "Brightenings"),
    ]:
        rate = 1e5 * counts[key] / counts.support
        x = np.arange(2) + delta
        ax.bar(x, rate, width=0.28, color=color, label=name, zorder=3)
        for t, y in zip(x, rate):
            ax.text(
                t,
                y * 1.14,
                f"{y:.2g}" if y < 1 else f"{y:.0f}",
                color=color,
                ha="center",
                va="bottom",
                fontweight="bold",
                fontsize=10,
            )
    ax.set_yscale("log")
    ax.minorticks_off()
    ax.set_ylim(0.15, 2300)
    ax.set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
    ax.set_xlim(-0.58, 1.58)
    ax.set_ylabel("Singletons per 100,000 trials")
    ax.set_xticks(
        [0.0, 1.0],
        [
            f"Blurred or shallow\n{counts.support[False]:,} trials",
            f"Better images\n{counts.support[True]:,} trials",
        ],
    )
    ax.set_title("Image quality and isolated events", loc="left", pad=36)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        frameon=False,
        ncol=2,
        fontsize=10,
        handlelength=1,
        handletextpad=0.5,
        borderaxespad=0,
    )


def injections(ax, anchors):
    d = read("injections")
    summary = (
        d[d["rank"].isin(anchors["rank"])].groupby(["duration", "loss"])[["n", "recovered"]].sum()
    )
    for j, (delta, loss, color) in enumerate([(-0.17, 12, "#508DA1"), (0.17, 25, SPACE)]):
        a = summary.xs(loss, level=1)
        value = 100 * a.recovered / a.n
        x = np.arange(3) + delta
        ax.bar(x, value, width=0.3, color=color, label=f"{loss}% loss", zorder=3)
        for k, r in zip(x, value):
            ax.text(
                k,
                r + 1.5,
                f"{r:.1f}%" if r >= 0.05 else ("<0.1%" if r > 0 else "0%"),
                color=INK,
                ha="center",
                va="bottom",
                fontweight="bold",
                fontsize=10,
            )
    ax.set_title("Injected dips recovered in TESS", loc="left", pad=36)
    ax.set_ylim(0, 115)
    ax.set_yticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100"])
    ax.set_ylabel("Passing every check (%)")
    ax.set_xticks([0, 1, 2], ["30 s", "200 s", "600 s"])
    ax.set_xlabel("Duration of inserted dip")
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        frameon=False,
        ncol=2,
        fontsize=10,
        handlelength=1,
        handletextpad=0.5,
        borderaxespad=0,
    )


def make():
    n = read("nominations")
    primary = n[n.primary].copy()
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.titleweight": "bold",
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.labelpad": 8,
        }
    )
    fig = plt.figure(figsize=(11.7, 8.1), facecolor="white")
    grid = fig.add_gridspec(
        2,
        2,
        left=0.094,
        right=0.969,
        top=0.88,
        bottom=0.115,
        wspace=0.32,
        hspace=0.79,
        height_ratios=(1.03, 1.0),
    )
    upper = fig.add_subplot(grid[0, :])
    lower = [fig.add_subplot(grid[1, j]) for j in range(2)]
    for axis in (upper, *lower):
        setup(axis)
    panels(upper, primary)
    quality(lower[0])
    injections(lower[1], primary)
    fig.text(
        0.094,
        0.012,
        "Better images have seeing of 0.9–3.8 arcsec and a limiting magnitude of at least 18. "
        "Injections use the measured aperture light.",
        fontsize=9.4,
        color=MUTED,
    )
    fig.savefig(ROOT / "palomar.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    make()
