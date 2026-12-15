"""Diagnostic panels for the phase and color tests."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from retrieve import ROOT, SCRATCH
from wise import visit

INK = "#192f45"
TEAL = "#007576"
AMBER = "#bd5027"
GRAY = "#546b81"
GRID = "#d8e2eb"
PLUM = "#775184"


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.edgecolor": GRID,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "font.size": 10.2,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 11,
            "axes.titlesize": 12.6,
            "figure.facecolor": "white",
        }
    )
    fig, ax = plt.subplots(3, 2, figsize=(13.1, 10.8))
    fig.subplots_adjust(
        left=0.077, right=0.975, bottom=0.092, top=0.825, hspace=0.55, wspace=0.24
    )
    fig.text(
        0.035,
        0.956,
        "LHS 1817    /    The infrared variation changed with wavelength and year",
        fontsize=18,
        weight="bold",
        va="center",
    )
    fig.text(
        0.035,
        0.921,
        "The orbital period is 7.438 hours. A phase of zero marks the published conjunction. Curves on the left show single sinusoids.",
        fontsize=11,
        color=GRAY,
    )
    fig.legend(
        handles=[
            Line2D([], [], marker="o", ms=5, color=TEAL, label="March 2010"),
            Line2D(
                [],
                [],
                marker="s",
                ms=5,
                color=AMBER,
                lw=1.5,
                ls="--",
                label="September 2010",
            ),
            Line2D([], [], lw=1.4, color=GRAY, ls=":", label="Estimated photosphere"),
        ],
        loc="upper left",
        bbox_to_anchor=(0.028, 0.906),
        frameon=False,
        ncol=3,
        fontsize=10.4,
    )
    d = pd.read_csv(ROOT / "wise.csv")
    d = d[(d.source == "LHS1817") & d.quality]
    stats = pd.read_csv(ROOT / "harmonics.csv")
    stats = stats[stats.source == "LHS1817"]
    x = np.linspace(0, 1, 400)

    def wave(record):
        return (
            record["mean"]
            + record.cos * np.cos(2 * np.pi * x)
            + record.sin * np.sin(2 * np.pi * x)
        )

    for axis in ax.flat:
        axis.set_axisbelow(True)
        axis.grid(axis="y", color=GRID, linewidth=0.7, alpha=0.84)
        axis.tick_params(length=3, color="#aebdcc")
    for axis in [*ax[:, 0], ax[0, 1], ax[1, 1]]:
        axis.set(
            xlim=(-0.023, 1.023),
            xticks=[0, 0.25, 0.5, 0.75, 1.0],
            xlabel="Orbital phase",
        )
    for j, (band, label) in enumerate(
        [
            (2, "A   W2   ·   4.6 μm"),
            (3, "B   W3   ·   12 μm"),
            (4, "C   W4   ·   22 μm"),
        ]
    ):
        axis = ax[j, 0]
        axis.set_title(label)
        axis.set_ylabel("Flux / photosphere")
        axis.axhline(1, lw=1.4, c=GRAY, ls=":")
        for run, color, pt, line in [
            ("three", AMBER, "s", "--"),
            ("four", TEAL, "o", "-"),
        ]:
            if run == "three" and band == 4:
                continue
            v = visit(d[(d.band == band) & (d.run == run)])
            info = stats[(stats.run == run) & (stats.band == band)].iloc[0]
            axis.errorbar(
                v.phase,
                v.relative,
                yerr=v.error,
                fmt=pt,
                markersize=5,
                mew=0.65,
                mec="white",
                color=color,
                capsize=2,
                elinewidth=0.9,
                alpha=0.78 if band == 3 and run == "three" else 0.94,
            )
            axis.plot(x, wave(info), color=color, ls=line, lw=1.9)
        if band == 4:
            axis.text(
                0.025,
                0.924,
                "One campaign, 13 scans",
                transform=axis.transAxes,
                color=GRAY,
                fontsize=9.4,
            )
    folds = pd.read_csv(ROOT / "folded.csv")
    axis = ax[0, 1]
    designs = [
        (19, TEAL, "o"),
        (20, "#69b6b0", "s"),
        (59, PLUM, "^"),
        (60, "#c798bd", "v"),
    ]
    for sec, color, sym in designs:
        u = folds[(folds.sector == sec) & (folds["product"] == "PDCSAP")]
        axis.plot(
            (u.bin + 0.5) / 60,
            100 * u["median"],
            c=color,
            marker=sym,
            markersize=2.8,
            lw=1.4,
            label=f"Sector {sec}",
        )
    axis.set_title("D   TESS   ·   the optical peak shifts")
    axis.set(ylabel="Detrended flux change (%)", ylim=(-3.0, 2.4))
    axis.legend(
        loc="lower left",
        frameon=False,
        fontsize=8.5,
        ncol=2,
        columnspacing=0.8,
        handletextpad=0.3,
    )
    axis = ax[1, 1]
    ref = visit(d[(d.band == 2) & (d.run == "four")]).set_index("scan_id")
    a = visit(d[(d.band == 3) & (d.run == "four")]).set_index("scan_id")
    b = ref.loc[a.index]
    color = a.relative / b.relative
    err = np.hypot(a.error / b.relative, color * b.error / b.relative)
    axis.errorbar(
        a.phase,
        color,
        yerr=err,
        fmt="o",
        ms=5,
        color=TEAL,
        mec="white",
        mew=0.7,
        capsize=2,
        elinewidth=0.9,
    )
    q = pd.read_csv(ROOT / "color_change.csv")
    axis.plot(x, wave(q[(q.run == "four") & (q.band == 3)].iloc[0]), c=TEAL, lw=1.9)
    axis.axhline(1, color=GRAY, lw=1.4, ls=":")
    axis.set_title("E   March 2010   ·   the color also changes")
    axis.set(ylabel="W3 / W2 relative to photosphere", ylim=(0.96, 1.39))
    axis.text(
        0.025,
        0.13,
        "Ratio semiamplitude   6.1 ± 1.1%",
        transform=axis.transAxes,
        color=INK,
        fontsize=9.5,
    )
    axis = ax[2, 1]
    late = pd.read_csv(ROOT / "seasons.csv")
    for name, color in [("ref1", "#b6c1d0"), ("ref2", "#b6c1d0"), ("LHS1817", TEAL)]:
        sub = late[(late.source == name) & (late.band == 2)]
        year = 2000.0 + (sub.mjd - 51544.5) / 365.25
        if name == "LHS1817":
            axis.errorbar(
                year,
                100 * sub.frac,
                yerr=100 * sub.frac_err,
                fmt="o",
                ms=4.5,
                mew=0.6,
                mec="white",
                color=color,
                elinewidth=0.85,
                capsize=2,
                label="LHS 1817",
            )
        else:
            axis.scatter(
                year,
                100 * sub.frac,
                c=color,
                s=15,
                marker="x",
                lw=1,
                label="Two field stars" if name == "ref1" else None,
            )
    for j, row in enumerate(stats[stats.band == 2].itertuples()):
        axis.errorbar(
            2010.21 + j * 0.53,
            100 * row.frac,
            yerr=100 * row.frac_err,
            fmt="o" if j == 0 else "s",
            mew=0.6,
            mec="white",
            c=TEAL if j == 0 else AMBER,
            capsize=2,
        )
    axis.set_title("F   W2   ·   the strong 2010 signal fades")
    axis.set(
        xlabel="Year",
        ylabel="Orbital semiamplitude (%)",
        ylim=(-0.4, 7.3),
        xlim=(2009.6, 2024.9),
        xticks=[2010, 2013, 2016, 2019, 2022, 2024],
    )
    axis.legend(frameon=False, loc="upper right", fontsize=9)
    fig.text(
        0.035,
        0.029,
        "Sources   WISE and NEOWISE single-exposure photometry from IRSA, TESS light curves from MAST and the orbit from Winters et al. (2020).",
        fontsize=9.6,
        color=GRAY,
    )
    fig.savefig(ROOT / "phase_check.png", dpi=150, bbox_inches="tight", pad_inches=0.18)
    fig.savefig(SCRATCH / "preview.png", dpi=92, bbox_inches="tight", pad_inches=0.15)


if __name__ == "__main__":
    main()
