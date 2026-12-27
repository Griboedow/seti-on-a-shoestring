"""Show the withheld four-hour predictions alongside the corresponding sky changes."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from phot import ROOT, clean

BLUE, INK, RED, TEAL, GRID = ("#18638d", "#142c47", "#b6401f", "#08765e", "#d8e2eb")


def run():
    data = clean(pd.read_csv(ROOT / "test.csv.gz"))
    events = pd.read_csv(ROOT / "events.csv")
    p = pd.read_csv(ROOT / "locked.csv").period.iloc[0]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.8), gridspec_kw={"width_ratios": [1.8, 1]})
    fig.subplots_adjust(left=0.086, right=0.958, top=0.74, bottom=0.2, wspace=0.18, hspace=0.48)
    fig.text(0.05, 0.919, "Two forecasts for TIC 375033106", color=INK, weight="bold", size=19)
    fig.text(
        0.05,
        0.86,
        "The sky changed sharply before the first window and during the second. Shading marks the four-hour predictions.",
        color=INK,
        size=11,
    )
    for (a, b), r in zip(axes, events[np.isclose(events.period, p)].itertuples(), strict=True):
        d = data[(data.sector == r.sector) & (abs(data.bjd - r.bjd) <= 0.5)]
        dt = (d.bjd - r.bjd) * 24
        loss = d.large - np.mean(d.large[abs(dt) >= 6])
        a.scatter(dt, loss, color=BLUE, s=8, alpha=0.27, lw=0)
        med = loss.groupby(np.floor(dt * 2)).mean()
        a.plot(med.index / 2 + 0.25, med, lw=2.1, color=INK)
        a.axhline(0, color=TEAL, ls="--", lw=1)
        bg = d.background - np.median(d.background)
        b.plot(dt, bg, color=RED, lw=1.1)
        for ax in (a, b):
            ax.axvspan(-2, 2, alpha=0.11, lw=0, color=TEAL)
            ax.grid(axis="y", color=GRID, lw=0.7)
            ax.set_xlim(-12, 12)
            ax.set_xticks(np.arange(-12, 13, 4))
            ax.set_axisbelow(True)
            for side in ax.spines.values():
                side.set_visible(False)
            ax.tick_params(length=0, pad=4, labelcolor=INK)
        a.set_title(
            f"Sector {r.sector}    ·    {r.date[:10]}    ·    Aperture flux (e⁻/s)",
            loc="left",
            size=11,
            color=INK,
            pad=9,
            weight="bold",
        )
        b.set_title(
            "Sky change (e⁻/s per pixel)", loc="left", size=11, color=INK, pad=9, weight="bold"
        )
    fig.text(0.51, 0.103, "Hours from predicted midpoint", ha="center", color=INK, size=11)
    fig.text(
        0.057,
        0.039,
        "Left   Individual frames and 30-minute means relative to distant flanks.      Right   Fitted sky relative to the daily median, on separate scales.",
        color=INK,
        size=9,
    )
    fig.savefig(ROOT / "forecasts.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
