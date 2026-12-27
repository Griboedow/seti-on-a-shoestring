"""Plot the measured selection response and the geometry of the five missing bins."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from bridge import MID
from scan import HERE

ink = "#172c43"
soft = "#526679"
teal = "#00786d"
orange = "#b7501a"
blue = "#4059ab"
paper = "#fafbf9"


def figure():
    full = pd.read_csv(HERE / "injections.csv")
    edge = pd.read_csv(HERE / "edge_power.csv")
    plt.rcParams.update(
        {
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": soft,
            "ytick.color": soft,
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "figure.facecolor": paper,
            "axes.facecolor": paper,
        }
    )
    fig = plt.figure(figsize=(11.4, 6.6))
    fig.text(
        0.064,
        0.923,
        "A two-day dip can straddle the break in TESS coverage",
        fontsize=18,
        weight="bold",
    )
    n = full[full.group == "primary"].n.iloc[0]
    fig.text(
        0.065,
        0.873,
        f"Sector 54   /   {n:,} primary stars   /   Simulated 20% peak losses in delivered light curves",
        fontsize=11,
        color=soft,
    )
    top = fig.add_axes((0.091, 0.555, 0.851, 0.235))
    top.axvspan(-15, 15, color="#dce1e8")
    for sgn in [-1, 1]:
        for lo, hi, c in [(15, 21, teal), (21, 27, orange)]:
            top.axvspan(sgn * lo, sgn * hi, color=c, alpha=0.16)
    top.plot([-45, -24, -12, 12, 24, 45], [100, 100, 80, 80, 100, 100], lw=2.2, color=ink)
    top.text(0, 96, "30 h without usable bins", color=ink, ha="center", weight="bold")
    for sgn in [-1, 1]:
        top.text(18 * sgn, 104, "Inner", ha="center", color=teal, weight="bold")
        top.text(24 * sgn, 104, "Outer", ha="center", color=orange, weight="bold")
    top.set(
        xlim=(-42, 42),
        ylim=(78, 108),
        xticks=np.arange(-36, 37, 12),
        yticks=[80, 90, 100],
        ylabel="Target flux (%)",
        xlabel=f"Hours from the middle of the break  (BTJD {2770 + MID / 4:.3f})",
    )
    top.tick_params(length=0)
    top.grid(axis="y", color="white", linewidth=1.5)
    top.set_axisbelow(True)
    bot = fig.add_axes((0.091, 0.123, 0.851, 0.252))
    w = 0.215
    x = np.arange(4)
    for dx, source, metric, c, label in [
        (
            -w,
            full[(full.group == "primary") & (full.center == 2776)],
            "same_window",
            blue,
            "Away from break",
        ),
        (
            0,
            edge[(edge.group == "primary") & (edge.side == 2)],
            "both",
            orange,
            "At break, inner + outer",
        ),
        (
            w,
            edge[(edge.group == "primary") & (edge.side == 1)],
            "both",
            teal,
            "At break, inner only",
        ),
    ]:
        h = source[source.depth == 0.2].set_index("days").loc[[2, 3, 4, 6], metric].values
        bot.bar(x + dx, h / n * 100, width=w * 0.92, color=c, label=label)
        for cx, v in zip(x + dx, h):
            bot.text(
                cx, v / n * 100 + 2, f"{v:d}", ha="center", fontsize=10, color=c, weight="bold"
            )
    bot.set(
        xticks=x,
        xticklabels=["2 days", "3 days", "4 days", "6 days"],
        ylabel="Recovered (%)",
        yticks=[0, 25, 50, 75, 100],
        ylim=(0, 114),
        xlim=(-0.48, 3.48),
    )
    bot.tick_params(length=0)
    bot.grid(axis="y", color="#dce1e8")
    bot.set_axisbelow(True)
    bot.legend(loc="lower center", bbox_to_anchor=(0.5, 1.016), frameon=False, ncol=3, fontsize=10)
    fig.text(
        0.065,
        0.032,
        "Numbers count stars passing in both reductions. The inner bins alone cannot establish that the loss lasted 48 hours.",
        color=soft,
        fontsize=10,
    )
    fig.savefig(HERE / "gap.png", dpi=166)
    plt.close(fig)


if __name__ == "__main__":
    figure()
