"""Draw the empirical holdout comparison."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator

from retrieve import root


def run():
    data = pd.read_csv(root / "rh120_fits.csv")
    data = data.loc[data.balance_nights & data.held_out_window.gt(0)]
    d = data.pivot(index="held_out_window", columns="model", values="median_arcsec")
    color1 = "#0A6E76"
    color2 = "#B44723"
    ink = "#162C3C"
    muted = "#465D6B"
    fig = plt.figure(figsize=(10.7, 5.2), facecolor="white")
    ax = fig.add_axes((0.20, 0.265, 0.75, 0.53))
    fig.text(
        0.044,
        0.887,
        "2006 RH120  /  Predicting withheld observations",
        fontsize=18,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.044,
        0.805,
        "The extra correction increased the median error in three of four campaigns.",
        fontsize=13,
        color=muted,
    )
    ax.set_xscale("log")
    labels = ["September 2006", "December 2006", "March 2007", "June 2007"]
    ax.set_yticks([3, 2, 1, 0], labels)
    ax.set_ylim(-0.45, 3.54)
    ticks = [0.5, 1, 2, 5, 10, 20, 50]
    ax.set_xlim(0.43, 69)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(
        FixedFormatter(["0.5", "1", "2", "5", "10", "20", "50"])
    )
    ax.xaxis.set_minor_locator(NullLocator())
    ax.grid(axis="x", color="#DDE4E7", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for i, r in d.iterrows():
        y = 4 - i
        ax.plot([r.smooth, r.feedback], [y, y], color="#AFBFC6", lw=2, zorder=1)
        for key, c, mark, off in [
            ("smooth", color1, "o", -15),
            ("feedback", color2, "D", 10),
        ]:
            v = r[key]
            ax.scatter(
                v,
                y,
                s=56,
                marker=mark,
                color=c,
                zorder=2,
                label=(
                    "Smooth acceleration" if key == "smooth" else "With 1 au feedback"
                )
                if i == 1
                else None,
            )
            ax.annotate(
                f"{v:.2f}",
                (v, y),
                xytext=(0, off),
                textcoords="offset points",
                ha="center",
                color=c,
                fontsize=10,
                weight="bold",
            )
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#AFBFC6")
    ax.tick_params(axis="both", length=0, pad=8, colors=ink, labelsize=11)
    fig.legend(
        loc="lower left",
        bbox_to_anchor=(0.027, 0.058),
        ncols=2,
        frameon=False,
        fontsize=11,
        handletextpad=0.35,
        columnspacing=1.5,
    )
    fig.text(
        0.95,
        0.10,
        "Median angular error, arcsec  ·  log scale",
        weight="normal",
        color=muted,
        fontsize=10,
        ha="right",
    )
    fig.text(
        0.044,
        0.025,
        "136 ESA NEOCC optical positions. Local refits around the full-arc JPL Horizons solution 55.",
        fontsize=9,
        color=muted,
    )
    fig.savefig(root / "rh120_holdout.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
