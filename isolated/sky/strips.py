"""Small multiples of each individual measurement, with concurrent field controls."""

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from plot import BLUE, GRAY, GRID, INK, RED, ROOT, TEAL, plt


def run():
    data = (
        pd.read_csv(ROOT / "ranked.csv")
        .merge(pd.read_csv(ROOT / "detector.csv"))
        .merge(pd.read_csv(ROOT / "series.csv.gz"))
    )
    field = pd.read_csv(ROOT / "simultaneous.csv")
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.spines.top": False,
            "axes.spines.left": False,
            "axes.spines.right": False,
            "axes.edgecolor": GRAY,
        }
    )
    fig, axes = plt.subplots(5, 2, figsize=(11, 8), gridspec_kw={"width_ratios": [1.18, 1]})
    fig.subplots_adjust(left=0.245, right=0.955, top=0.765, bottom=0.155, hspace=0.22, wspace=0.27)
    fig.text(0.05, 0.926, "Which dips lasted across the detector array?", size=20, weight="bold")
    fig.text(
        0.05,
        0.878,
        "Each Gaia detector samples the star about 4.86 seconds after its predecessor.",
        size=11,
    )
    fig.text(0.245, 0.805, "Loss on each detector", size=11, weight="bold")
    fig.text(0.685, 0.805, "Other stars on the same row", size=11, weight="bold")
    for (a, b), r in zip(axes, data.itertuples(), strict=True):
        f = np.array([getattr(r, "af_flux" + str(i)) for i in range(1, 10)])
        p = np.array([getattr(r, "phot_ccd_proc_flags" + str(i)) for i in range(1, 10)])
        loss = 100 * (1 - f / r.baseline)
        a.axhline(100 * r.g_loss, lw=1, color=GRAY, ls="--")
        a.plot(range(1, 10), loss, color=GRID, zorder=1)
        for k, g in enumerate(p):
            a.scatter(
                [k + 1],
                [loss[k]],
                color=BLUE if g == 128 else (TEAL if not g else RED),
                marker="o" if g in [0, 128] else "x",
                s=30,
                zorder=2,
            )
        a.set(ylim=(-2, 41), xlim=(0.5, 9.5), yticks=[0, 20, 40], xticks=range(1, 10))
        a.set_yticklabels(["0%", "20%", "40%"])
        a.grid(color=GRID, axis="y", zorder=0)
        a.text(
            -0.58, 0.65, str(r.source_id), transform=a.transAxes, size=9.8, color=INK, weight="bold"
        )
        a.text(
            -0.58,
            0.31,
            f"Sector {r.sector}   •   G loss {100 * r.g_loss:.1f}%",
            transform=a.transAxes,
            color=INK,
            size=9,
        )
        s = field[(field.target == r.source_id) & (field.seconds.abs() <= 15)]
        inside = s[s.loss.abs() < 0.09]
        b.scatter(inside.seconds, 100 * inside.loss, s=12, alpha=0.72, color=GRAY, zorder=2)
        for k in s[s.loss < -0.09].itertuples():
            b.scatter(k.seconds, -7, marker="v", color=RED, s=24)
            b.text(
                k.seconds + 1.6,
                -7,
                f"+{-100 * k.loss:.1f}% gain",
                color=RED,
                fontsize=8,
                va="center",
            )
        b.set(xlim=(-16, 16), ylim=(-9, 9), xticks=[-15, -10, -5, 0, 5, 10, 15], yticks=[-5, 0, 5])
        b.set_yticklabels(["−5%", "0%", "5%"])
        b.axhline(0, color=GRID, lw=1, zorder=0)
        b.text(0.99, 0.78, f"{len(s)} stars", ha="right", transform=b.transAxes, fontsize=9)
        if a != axes[-1, 0]:
            a.tick_params(labelbottom=False)
            b.tick_params(labelbottom=False)
        for ax in (a, b):
            ax.tick_params(length=0, pad=4, labelsize=9)
    axes[-1, 0].set_xlabel("Gaia detector number")
    axes[-1, 1].set_xlabel("Seconds from the target crossing")
    symbols = [
        Line2D([], [], marker=m, linestyle="none", color=c, label=l)
        for c, m, l in [
            (BLUE, "o", "Rejected from mean"),
            (TEAL, "o", "Retained"),
            (RED, "x", "Other flag"),
        ]
    ]
    fig.legend(
        handles=symbols,
        loc="lower left",
        bbox_to_anchor=(0.038, 0.017),
        ncol=3,
        frameon=False,
        fontsize=9,
    )
    fig.text(0.595, 0.039, "Different vertical scales. Positive values indicate losses.", size=9)
    fig.savefig(ROOT / "detectors.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
