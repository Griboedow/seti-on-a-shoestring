"""Plot the locked secondary predictions and scores of each measured event."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BLUE, INK, RED, TEAL, GRID = ("#18638d", "#142c47", "#b6401f", "#08765e", "#d8e2eb")


def run():
    profiles = pd.read_csv(ROOT / "profiles.csv")
    events = pd.read_csv(ROOT / "events.csv")
    forecasts = pd.read_csv(ROOT.parent / "ground" / "secondary.csv").set_index("tic")
    summary = pd.read_csv(ROOT / "summary.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11.7, 7.1), gridspec_kw={"width_ratios": [1.47, 1]})
    fig.subplots_adjust(left=0.088, right=0.958, top=0.745, bottom=0.2, wspace=0.19, hspace=0.57)
    fig.text(
        0.05,
        0.924,
        "A second eclipse, predicted from the ground",
        color=INK,
        weight="bold",
        size=19,
    )
    fig.text(
        0.05,
        0.861,
        "ZTF fixed the shaded time intervals. All points below come from later TESS sectors excluded from the fits.",
        color=INK,
        size=11,
    )
    for (a, b), r in zip(axes, summary.itertuples(), strict=True):
        p = forecasts.loc[r.tic]
        group = profiles[profiles.tic == r.tic]
        lines = group.groupby("bin").loss
        h = lines.median().index.to_numpy() / 6
        a.axvspan(-12 * p.duration, 12 * p.duration, color=TEAL, alpha=0.09, lw=0)
        a.axvline(0, color=TEAL, lw=1, ls="--")
        a.axhline(0, color=INK, lw=0.65)
        a.fill_between(
            h,
            -lines.quantile(0.25).to_numpy(),
            -lines.quantile(0.75).to_numpy(),
            color=BLUE,
            alpha=0.15,
            lw=0,
        )
        a.plot(h, -lines.median(), color=BLUE, lw=1.9)
        a.scatter(
            r.centroid_hours,
            -r.peak,
            marker="D",
            s=34,
            edgecolor="white",
            color=RED,
            lw=0.6,
            zorder=3,
        )
        a.set_xlim(-24 * p.duration, 24 * p.duration)
        a.set_title(
            f"TIC {r.tic}    ·    Phase {p.phase:.3f}    ·    Offset {r.centroid_hours:+.2f} h",
            loc="left",
            color=INK,
            weight="bold",
            size=11.3,
            pad=12,
        )
        a.set_ylabel("Flux change (e⁻/s)", color=INK, size=10)
        d = events[(events.kind == "secondary") & (events.tic == r.tic)].sort_values("bjd")
        x = np.arange(len(d))
        b.axhline(5, color=RED, lw=1, ls="--")
        b.axhline(0, color=INK, lw=0.6)
        b.scatter(x - 0.11, d.weaker, color=TEAL, s=29, zorder=3)
        b.scatter(x + 0.11, d.block_score, edgecolor=INK, facecolor="white", s=28, zorder=3)
        b.set_title(
            f"{r.supported} of {r.measured} pass    ·    {(d.block_score >= 5).sum()} with hour blocks",
            loc="left",
            color=INK,
            weight="bold",
            size=11.3,
            pad=12,
        )
        b.set_xticks(x, d.sector.to_numpy())
        b.set_xlim(-0.6, len(d) - 0.4)
        b.set_ylim(bottom=min(-1.2, d.block_score.min() - 0.35, d.weaker.min() - 0.35))
        for ax in (a, b):
            ax.grid(axis="y", color=GRID, lw=0.65)
            ax.set_axisbelow(True)
            for side in ax.spines.values():
                side.set_visible(False)
            ax.tick_params(length=0, pad=5, labelcolor=INK, labelsize=9)
    axes[1, 0].set_xlabel("Hours from predicted midpoint", color=INK, labelpad=8)
    axes[1, 1].set_xlabel("TESS sector of each eclipse", color=INK, labelpad=8)
    fig.text(
        0.057,
        0.061,
        "Left   Median in ten-minute bins with the middle 50% of measurements. Diamonds mark the measured center at peak depth.",
        color=INK,
        size=9,
    )
    fig.text(
        0.057,
        0.03,
        "Right   Weaker aperture score for each event. Solid points use individual exposures, open points use one-hour blocks. Dashed line at five.",
        color=INK,
        size=9,
    )
    fig.savefig(ROOT / "forecast.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
