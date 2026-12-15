"""Render target measurements and blind-control recoveries from the public tables."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from prepare import ROOT, TARGET
from shared import INJECT, PK

ink = "#193248"
light = "#667D8D"
colors = {1: "#12658E", 2: "#A74F12"}
back = "#F6FAFC"
gray = "#4B6573"


def main():
    df = pd.read_csv(ROOT / "target_scans.csv").query("method=='primary'")
    allfit = pd.read_csv(ROOT / "harmonics.csv").query("method=='primary' and usable")
    s = pd.read_csv(ROOT / "sensitivity.csv").query("method=='primary'")
    plt.rcParams.update(
        {
            "font.size": 10.2,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.edgecolor": "#BECDD2",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "xtick.color": gray,
            "ytick.color": gray,
            "figure.facecolor": "white",
            "axes.facecolor": back,
        }
    )
    fig, axes = plt.subplots(3, 2, figsize=(11.6, 9.2), height_ratios=[1, 1, 1.08])
    fig.subplots_adjust(
        left=0.105, right=0.976, bottom=0.092, top=0.835, hspace=0.64, wspace=0.16
    )
    fig.text(
        0.055,
        0.949,
        "LHS 1817   /   Infrared variability outside the saturated core",
        weight="bold",
        fontsize=17,
    )
    fig.text(
        0.055,
        0.911,
        "Each point on a light curve represents one scan. Every fit excludes the central disk of radius 2 pixels.",
        fontsize=11,
        color=gray,
    )
    xx = np.linspace(0, 1, 300)
    for col, run in enumerate(["four", "three"]):
        season = {"four": "March 2010", "three": "September 2010"}[run]
        phase0 = PK[run]
        a = 2 * np.pi * (xx - phase0)
        for i, b in enumerate((1, 2)):
            ax = axes[i, col]
            t = df[(df.run == run) & (df.band == b)]
            r = s[(s.run == run) & (s.band == b)].iloc[0]
            m = allfit.loc[
                (allfit.run == run)
                & (allfit.band == b)
                & allfit.designation.eq(TARGET),
                "mean",
            ].iloc[0]
            ax.axhline(0, lw=0.8, color="#AFC0C6")
            ax.plot(
                xx,
                100 * np.cos(a) * INJECT[run, b],
                lw=1.6,
                color="#43484F",
                ls=(0, (4, 3)),
                label="Expected",
            )
            ax.plot(
                xx,
                100 * (r.cosine * np.cos(a) + r.sine * np.sin(a)),
                lw=2.2,
                color=colors[b],
                label="Wing fit",
            )
            ax.scatter(
                t.phase,
                100 * (t.flux / m - 1),
                s=40,
                facecolor=colors[b],
                edgecolor="white",
                lw=0.8,
                zorder=3,
            )
            ax.set_title(
                (season + "   ·   " if i == 0 else "")
                + ("W1   3.4 µm" if b == 1 else "W2   4.6 µm"),
                loc="left",
                weight="bold",
                fontsize=11.2,
                pad=7,
            )
            ax.set_title(
                f"{r.signed_mJy:+.1f} ± {r.err_mJy:.1f} mJy",
                loc="right",
                color=colors[b],
                fontsize=10.6,
                pad=7,
            )
            ax.set_xlim(0, 1)
            ax.set_xticks(np.arange(0, 1.01, 0.2))
            if i == 1:
                ax.set_xlabel("Orbital phase", labelpad=4)
            ax.grid(axis="y", lw=0.5, color="#D6E4E9")
            if col == 0:
                ax.set_ylabel("Flux change (%)")
        ax = axes[2, col]
        u = allfit[
            (allfit.run == run) & (allfit.band == 1) & (allfit.designation != TARGET)
        ].sort_values("mag")
        r = s[(s.run == run) & (s.band == 1)].iloc[0]
        offset = np.linspace(-0.19, 0.19, len(u))
        ax.axvline(0, lw=0.75, color="#9FB2B9")
        ax.axvline(100 * INJECT[run, 1], color="#43484F", ls=(0, (4, 3)), lw=1.5)
        for y, key, color in [
            (2, "cosine", "#627D85"),
            (1, "injected_total", "#347857"),
        ]:
            for is_close, marker in [(False, "o"), (True, "D")]:
                idx = u.close.values == is_close
                ax.scatter(
                    100 * u.loc[idx, key],
                    y + offset[idx],
                    c=color,
                    s=32,
                    edgecolor="white",
                    lw=0.55,
                    marker=marker,
                    zorder=4,
                )
        ax.errorbar(
            r.cosine * 100,
            0,
            xerr=r.err * 100,
            fmt="o",
            color=colors[1],
            ms=7,
            lw=2,
            capsize=4,
            zorder=4,
        )
        ax.set_ylim(-0.5, 2.50)
        ax.set_yticks(
            [0, 1, 2],
            ["LHS 1817", "Injected", "Controls"] if col == 0 else ["", "", ""],
        )
        ax.set_title(
            f"W1   ·   {len(u)} held-out stars",
            weight="bold",
            loc="left",
            fontsize=11.2,
            pad=7,
        )
        ax.set_xlabel("Signed fraction at the W2 peak (%)")
        ax.grid(axis="x", lw=0.5, color="#D6E4E9")
    for row in (0, 1):
        m = np.max(np.abs([x.get_ylim() for x in axes[row]]))
        for ax in axes[row]:
            ax.set_ylim(-m, m)
    xmin, xmax = (
        min(x.get_xlim()[0] for x in axes[2]),
        max(x.get_xlim()[1] for x in axes[2]),
    )
    for ax in axes[2]:
        ax.set_xlim(xmin, xmax)
    marks = [
        Line2D([], [], lw=2.2, color=colors[1]),
        Line2D([], [], lw=2.2, color=colors[2]),
        Line2D([], [], lw=1.5, ls="--", color="#43484F"),
        Line2D([], [], marker="D", ms=5, color=gray, lw=0),
    ]
    fig.legend(
        marks,
        ["W1 fit", "W2 fit", "Expected peak signal", "Within 0.5 mag of LHS 1817"],
        loc="upper right",
        bbox_to_anchor=(0.976, 0.900),
        ncol=4,
        frameon=False,
        fontsize=9.6,
    )
    fig.text(
        0.055,
        0.021,
        "Labels above the curves give signed semiamplitudes at the fixed W2 peak. Error bars include the control scatter.",
        color=gray,
        fontsize=9.7,
    )
    fig.savefig(ROOT / "comparison.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
