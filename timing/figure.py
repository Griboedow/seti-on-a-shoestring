"""Diagnostic figure for the strongest repeated clock event."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, PercentFormatter

from search import ROOT

KOI = 2675.01
INK = "#172e46"
TEAL = "#086f77"
AMBER = "#b94f25"
GRAY = "#53697f"
GRID = "#d8e2eb"


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.edgecolor": GRID,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 11,
            "axes.titlesize": 13,
            "figure.facecolor": "white",
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(13.1, 8.9))
    fig.subplots_adjust(
        left=0.077, right=0.975, bottom=0.105, top=0.795, hspace=0.57, wspace=0.22
    )
    fig.text(
        0.038,
        0.949,
        "Kepler-1312 b    /    The apparent delay depends on how the transit is timed",
        fontsize=18,
        weight="bold",
        va="center",
    )
    fig.text(
        0.038,
        0.902,
        "The same Kepler observations were timed twice. Each series is shown relative to its own local linear prediction.",
        fontsize=11.2,
        color=GRAY,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                ms=6,
                color=INK,
                lw=0,
                label="Published times with adopted errors",
            ),
            Line2D(
                [],
                [],
                marker="D",
                ms=5,
                color=AMBER,
                lw=0,
                label="PDC flux fit, including planet c",
            ),
            Line2D(
                [], [], lw=8, color="#e1f1f0", label="Tested three-transit interval"
            ),
        ],
        loc="upper left",
        bbox_to_anchor=(0.034, 0.885),
        frameon=False,
        ncol=3,
        fontsize=10.5,
    )
    rank = pd.read_csv(ROOT / "ranked.csv").set_index("KOI").loc[KOI]
    fits = pd.read_csv(ROOT / "rechecked.csv")
    data = pd.read_csv(ROOT / "retimed.csv")
    for axis in ax.flat:
        axis.set_axisbelow(True)
        axis.grid(axis="y", color=GRID, linewidth=0.7, alpha=0.84)
        axis.tick_params(length=3, color="#aebdcc")
    for half, axis in enumerate(ax[0]):
        field = "a_" if half == 0 else "b_"
        sel = lambda d, half=half: d[
            (d.KOI == KOI)
            & (d.half == half)
            & (d.photometry == "pdc")
            & d.correct_other
        ]
        fit = sel(fits).iloc[0]
        rows = sel(data)
        x = rows.centered
        y = (
            rows.listed
            - rank[field + "wing_intercept"]
            - x * rank[field + "wing_slope"]
        )
        z = rows.fitted - fit.wing_intercept - x * fit.wing_slope
        axis.axvspan(-1.5, 1.5, color="#e1f1f0")
        axis.axhline(0, color=TEAL, linewidth=1)
        axis.errorbar(
            x - 0.095,
            y,
            yerr=rows.sigma,
            fmt="o",
            ms=4.5,
            mec="white",
            mew=0.5,
            ecolor="#92a6ba",
            color=INK,
            capsize=2,
            lw=0.95,
            zorder=3,
        )
        axis.scatter(
            x + 0.095,
            z,
            marker="D",
            s=24,
            c=AMBER,
            edgecolors="white",
            linewidths=0.5,
            zorder=4,
        )
        axis.set(
            xlim=(-11.8, 11.8),
            ylim=(-29, 32),
            xlabel="Orbits from the middle transit",
            ylabel="Timing residual (minutes)",
        )
        axis.xaxis.set_major_locator(MultipleLocator(2))
        axis.set_title(
            ("A   Early interval" if not half else "B   Later interval")
            + f"   ·   transit {int(fit.center)}"
        )
        axis.text(
            0.025,
            0.935,
            f"Mean delay   {rank[field + 'amplitude']:+.1f} min in catalog,  {fit.amplitude:+.1f} min on refit",
            transform=axis.transAxes,
            fontsize=9.6,
            color=GRAY,
        )
    axis = ax[1, 0]
    trials = pd.read_csv(ROOT / "trials.csv.gz")
    s = trials[
        (trials.cohort == "CONFIRMED") & (trials.model == "spectrum")
    ].top10_repeated
    threshold = rank.repeated
    q = np.quantile(s, 0.95)
    edges = np.linspace(1.75, 5.75, 35)
    axis.hist(s, bins=edges, color="#8abcc2", edgecolor="white", lw=0.8)
    axis.axvline(threshold, color=AMBER, lw=2.2)
    axis.axvline(q, color=INK, lw=1.6, ls="--")
    axis.set(
        xlabel="Best repeated score among the ten early leaders",
        ylabel="Control searches",
        xlim=(1.75, 5.75),
    )
    axis.set_title("C   Searches with randomized phases")
    axis.text(
        0.635,
        0.91,
        "321 of 1,999 controls\nmatched or beat the data",
        fontsize=9.6,
        transform=axis.transAxes,
        va="top",
        color=INK,
    )
    axis.text(
        0.635,
        0.64,
        f"Observed   {threshold:.2f}",
        color=AMBER,
        weight="bold",
        transform=axis.transAxes,
    )
    axis.text(
        0.635, 0.54, f"95th percentile   {q:.2f}", transform=axis.transAxes, color=INK
    )
    axis = ax[1, 1]
    inj = pd.read_csv(ROOT / "recovery.csv")
    axis.plot(
        inj.level,
        inj.early_exact / inj.trials,
        marker="o",
        color=GRAY,
        lw=1.8,
        ms=5,
        label="Early window only",
    )
    axis.plot(
        inj.level,
        inj.recovery,
        marker="o",
        color=TEAL,
        lw=2.5,
        ms=6,
        label="Both windows and selection",
    )
    axis.set(
        xlabel="Absolute shift in units of typical timing error",
        ylabel="Fraction recovered",
        ylim=(-0.02, 0.52),
        xticks=range(9),
    )
    axis.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axis.legend(frameon=False, loc="upper left", fontsize=9.5)
    axis.text(
        7.92,
        0.201,
        "17% recovered twice",
        ha="right",
        color=TEAL,
        fontsize=10,
        weight="bold",
    )
    axis.set_title("D   Simulated steps in real timing data")
    fig.text(
        0.038,
        0.026,
        "Sources   Holczer et al. (2016), NASA Exoplanet Archive and Kepler light curves from MAST. The two timing estimates share the same photons.",
        fontsize=9.4,
        color=GRAY,
    )
    fig.savefig(ROOT / "clock_check.png", dpi=155, bbox_inches="tight", pad_inches=0.18)
    fig.savefig(
        ROOT / "scratch" / "preview.png", dpi=95, bbox_inches="tight", pad_inches=0.15
    )


if __name__ == "__main__":
    main()
