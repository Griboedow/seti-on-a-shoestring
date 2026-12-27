"""Show the signal removed by close reference frames, on the same stars and images."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parent
BLUE, INK, RED, TEAL, GRID = ("#18638d", "#142c47", "#b6401f", "#08765e", "#d8e2eb")


def run():
    data = pd.read_csv(ROOT / "equal.csv")
    names = pd.read_csv(ROOT / "names.csv", dtype={"tic": "string"}).set_index("source_id")
    first = data[data["shift"] == 0].sort_values("gain", ascending=False)
    other = names.index[~names.index.isin(first.source_id)]
    ids = [*first.source_id, *other]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 7.85))
    fig.subplots_adjust(left=0.174, right=0.974, top=0.75, bottom=0.168, wspace=0.115)
    fig.text(0.05, 0.926, "How a real dip can disappear", color=INK, weight="bold", size=20)
    fig.text(
        0.05,
        0.865,
        "Exactly four reference frames on each side. The same 13 exposures were measured twice.",
        color=INK,
        size=11.6,
    )
    a.set_title(
        "Fraction of predicted loss recovered",
        loc="left",
        size=11.5,
        color=INK,
        pad=14,
        weight="bold",
    )
    b.set_title(
        "Change after moving the reference", loc="left", size=11.5, color=INK, pad=14, weight="bold"
    )
    for ax in (a, b):
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.axvline(0, color=INK, alpha=0.5, lw=0.8)
        ax.set_ylim(len(ids) - 0.45, -0.65)
        ax.set_yticks(range(len(ids)))
        ax.set_axisbelow(True)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.tick_params(length=0, pad=6, labelcolor=INK, labelsize=9.7)
    a.set_yticklabels(
        [
            ("TIC " + names.loc[t, "tic"]) if pd.notna(names.loc[t, "tic"]) else "Gaia 47565…5568"
            for t in ids
        ]
    )
    b.set_yticklabels([])
    a.set_xlim(-0.36, 1.12)
    a.set_xticks(np.arange(-0.25, 1.1, 0.25))
    b.set_xlim(-1.35, 1.12)
    b.set_xticks(np.arange(-1, 1.1, 0.5))
    b.axvspan(0.5, 1.15, lw=0, color=TEAL, alpha=0.08)
    b.axvline(0.5, lw=1, color=TEAL, ls="--")
    for i, t in enumerate(ids):
        off = data[(data.source_id == t) & (data["shift"] != 0)]
        for r in off.itertuples():
            b.scatter(
                max(-1.30, r.gain),
                i + r.shift * 0.022,
                s=21,
                marker="<" if r.gain < -1.3 else "o",
                color="#7791a5",
                alpha=0.7,
                edgecolor="none",
            )
        if i >= len(first):
            continue
        row = first.iloc[i]
        a.plot([row.near, row.far], [i, i], color="#a9bacc", lw=2, zorder=1)
        a.scatter(row.near, i, s=39, facecolor="white", edgecolor=BLUE, lw=1.5, zorder=2)
        a.scatter(row.far, i, s=36, edgecolor="white", facecolor=TEAL, lw=0.6, zorder=3)
        b.scatter(
            row.gain,
            i,
            s=46,
            color=TEAL if row.recovered else RED,
            edgecolor="white",
            lw=0.8,
            zorder=3,
        )
    a.axhspan(len(first) - 0.5, len(ids) - 0.5, color="#f2f5f8", lw=0)
    a.text(
        0.32,
        len(first) + 0.99,
        "Only offset controls available",
        color=INK,
        ha="center",
        va="center",
        size=9,
    )
    fig.text(
        0.174,
        0.089,
        "Open circles   Nearby frames       Filled circles   Distant frames",
        size=9,
        color=INK,
    )
    fig.text(0.605, 0.089, "Gray   92 shifted times       Color   Gaia time", size=9, color=INK)
    fig.text(
        0.05,
        0.032,
        "The 50% threshold is shaded. One negative control at −906% is marked at the left edge. Negative values mean the apparent loss shrank.",
        size=9,
        color=INK,
    )
    fig.savefig(ROOT / "levels.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
