"""Plot the measured event schedule, admissible planes and two controls."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FormatStrFormatter, PercentFormatter

from orbits import ROOT

INK = "#142e44"
GRAY = "#52697b"
BLUE = "#306994"
TEAL = "#00776f"
GOLD = "#b6531b"
PALE = "#cfdae2"


def prep(ax, title, note):
    ax.text(0, 1.15, title, transform=ax.transAxes, color=INK, size=13.1, weight="bold")
    ax.text(0, 1.055, note, transform=ax.transAxes, color=GRAY, size=9.6)
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.spines["bottom"].set_color(PALE)
    ax.grid(axis="y", color="#e0e8ed", lw=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, color=GRAY, labelcolor=INK, pad=5)
    ax.xaxis.label.set_color(GRAY)
    ax.yaxis.label.set_color(GRAY)


def main():
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 10.2, "axes.labelsize": 10.4}
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5))
    fig.subplots_adjust(
        left=0.083, right=0.96, top=0.801, bottom=0.114, wspace=0.265, hspace=0.71
    )
    fig.text(
        0.06,
        0.946,
        "HD 139139    /    Two matches are common in shuffled data",
        fontsize=20.8,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.06,
        0.903,
        "Can the same objects cross the star twice on different circular orbits in one plane?",
        fontsize=13.2,
        color=GRAY,
    )
    events = pd.read_csv(ROOT / "events.csv").query("suspect==0").set_index("event")
    edges = pd.read_csv(ROOT / "edges.csv").query("possible").sort_values("i_min_deg")
    pair = edges[edges.example]
    t0 = events.bkjd.iloc[0]
    ax = axes[0, 0]
    prep(
        ax,
        "27 dips at published times",
        "Marker area follows depth. Lines show one of three tied assignments.",
    )
    ax.errorbar(
        events.bkjd - t0,
        events.duration_h,
        yerr=events.duration_error_h,
        fmt="none",
        ecolor=GRAY,
        elinewidth=1.1,
        capsize=2.2,
    )
    ax.scatter(
        events.bkjd - t0,
        events.duration_h,
        s=events.depth_ppm * 0.26,
        c=BLUE,
        zorder=3,
        edgecolors="white",
        lw=0.8,
    )
    colors = {(4, 20): GOLD, (10, 21): TEAL}
    for r in pair.itertuples():
        d = events.loc[[r.first, r.second]]
        col = colors[r.first, r.second]
        ax.plot(d.bkjd - t0, d.duration_h, color=col, lw=2.1, zorder=2)
        ax.scatter(
            d.bkjd - t0,
            d.duration_h,
            s=d.depth_ppm * 0.32,
            edgecolors="white",
            lw=0.8,
            c=col,
            zorder=4,
        )
        for evt, row in d.iterrows():
            off = {4: (-18, 12), 10: (-5, 10), 20: (-7, 16), 21: (-4, 10)}[evt]
            ax.annotate(
                str(evt),
                (row.bkjd - t0, row.duration_h),
                xytext=off,
                textcoords="offset points",
                color=col,
                weight="bold",
                fontsize=10.4,
            )
    ax.set(
        xlim=(-2, 84),
        ylim=(0, 9),
        xlabel="Days since the first dip",
        ylabel="Duration (hours)",
        yticks=[0, 2, 4, 6, 8],
    )
    ax = axes[0, 1]
    prep(
        ax,
        "Only 10 pairings admit a full crossing",
        "A shared plane must cross both intervals. A dip can be used once.",
    )
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color="#e0e8ed", lw=0.7)
    ax.axvspan(
        pair.i_min_deg.max(),
        pair.i_max_deg.min(),
        color="#fde9d7",
        alpha=0.92,
        zorder=0,
    )
    for n, r in enumerate(edges.itertuples()):
        col = colors.get((r.first, r.second), BLUE)
        ax.plot(
            [r.i_min_deg, r.i_max_deg], [n, n], color=col, lw=5, solid_capstyle="round"
        )
    ax.set(
        xlim=(88.41, 89.12),
        ylim=(-0.6, len(edges) - 0.4),
        xlabel="Allowed orbital inclination (degrees)",
        yticks=range(len(edges)),
        yticklabels=[f"{a} + {b}" for a, b in zip(edges["first"], edges["second"])],
    )
    ax.tick_params(axis="y", labelsize=9.0)
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    for j, r in enumerate(edges.itertuples()):
        if r.example:
            ax.get_yticklabels()[j].set_color(colors[r.first, r.second])
            ax.get_yticklabels()[j].set_weight("bold")
    ax = axes[1, 0]
    prep(
        ax,
        "A two-pair match is ordinary",
        "49,999 shuffles preserve the event times and reshuffle shapes by half.",
    )
    z = pd.read_csv(ROOT / "null_counts.csv").query("parts==2 and n>0")
    ax.bar(z.K, z.fraction, color=[GOLD if k == 2 else BLUE for k in z.K], width=0.66)
    for row in z.itertuples():
        v = row.fraction
        txt = f"{v * 100:.1f}%" if v > 0.001 else "<0.01%"
        ax.text(row.K, v + 0.018, txt, ha="center", color=INK, size=10)
    ax.text(2, 0.33, "data", ha="center", color="white", size=9.5, weight="bold")
    ax.set(
        xlabel="Maximum disjoint pairs on one plane",
        ylabel="Fraction of shuffled catalogs",
        ylim=(0, 0.59),
        xticks=z.K,
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax = axes[1, 1]
    prep(
        ax,
        "Sensitivity to genuine returns",
        "300 mock catalogs per level. Vertical bars show 95% Wilson intervals.",
    )
    p = pd.read_csv(ROOT / "power.csv")
    for key, label, col, marker in [
        ("power", "Flagged by the test", TEAL, "o"),
        ("low_fraction", "Two or fewer pairs fit", GOLD, "s"),
    ]:
        y = p[key]
        lower, upper = (
            (p.power_low, p.power_high)
            if key == "power"
            else (p.low_fraction_lo, p.low_fraction_hi)
        )
        ax.errorbar(
            p.pairs,
            y,
            yerr=np.maximum(0, np.array([y - lower, upper - y])),
            label=label,
            color=col,
            fmt=marker + "-",
            ms=6.4,
            capsize=3,
            lw=1.8,
        )
    ax.set(
        xlim=(-0.5, 10.5),
        ylim=(-0.05, 1.06),
        xticks=p.pairs,
        xlabel="Genuine repeating pairs inserted",
        ylabel="Fraction of mock catalogs",
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.legend(frameon=False, fontsize=9.5, loc="best", labelcolor=INK)
    fig.text(
        0.06,
        0.028,
        "Rappaport et al. (2019), Table 1   •   Event 2 omitted as flagged by the authors. Sensitivity assumes a complete record of the selected crossings.",
        fontsize=9.7,
        color=GRAY,
    )
    fig.savefig(ROOT / "returns.png", dpi=154)
    plt.close(fig)


if __name__ == "__main__":
    main()
