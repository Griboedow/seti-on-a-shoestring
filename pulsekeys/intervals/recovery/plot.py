"""Render the two distinct recovery endpoints from the saved simulation totals."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#142D47", "#52697A", "#DFE7EB"
TEAL, AMBER, BLUE = "#007A76", "#B65416", "#4865AB"


def chart():
    report = json.loads((HERE / "summary.json").read_text())
    linked, shuffled = [
        [r for r in report["results"] if r["kind"] == k] for k in ("linked", "permuted")
    ]
    x = np.arange(len(linked))
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.2, 5.7))
    fig.subplots_adjust(left=0.07, bottom=0.22, top=0.74, right=0.97, wspace=0.25)
    fig.text(0.055, 0.917, "Signal detection and event recovery", size=20, weight="bold", color=INK)
    fig.text(
        0.055,
        0.853,
        f"{report['eligible']} recorded backgrounds   /   {linked[0]['trials']} trials at each amplitude and sign rule",
        size=12,
        color=MUTED,
    )
    for ax, title in zip(
        (a, b), ("Trials passing the source screen", "Events recovered with exact time and sign")
    ):
        ax.set_title(title, loc="left", fontsize=13, weight="bold", color=INK, pad=12)
        ax.set_xticks(x, [f"{r['height']:g}×" for r in linked])
        ax.set_xlabel("Added contrast in units of measured noise", labelpad=9, color=MUTED)
        ax.tick_params(length=0, pad=7, colors=MUTED)
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color=GRID)
        ax.set_axisbelow(True)
        ax.set_xlim(-0.49, len(x) - 0.51)
    a.set_ylim(0, 400)
    for rows, dx, color, label in (
        (linked, -0.17, TEAL, "Linked signs"),
        (shuffled, 0.17, AMBER, "Shuffled signs"),
    ):
        bars = a.bar(x + dx, [r["passes"] for r in rows], width=0.31, color=color, label=label)
        a.bar_label(bars, padding=4, color=color, weight="bold", size=11)
    b.set_ylim(0, 1.04)
    b.yaxis.set_major_formatter(PercentFormatter(1))
    for rows, field, color, label, marker in (
        (linked, "decoding", TEAL, "Linked", "o"),
        (linked, "after_cut", BLUE, "First 128 removed", "o"),
        (shuffled, "decoding", AMBER, "Shuffled", "s"),
    ):
        y = [r[field]["time_and_sign"] for r in rows]
        if field == "after_cut":
            b.plot(
                x,
                y,
                marker=marker,
                markersize=13,
                markerfacecolor="none",
                markeredgewidth=1.6,
                color=color,
                linestyle="none",
                label=label,
            )
        else:
            b.plot(x, y, marker=marker, markersize=6, color=color, linewidth=2.2, label=label)
    for ax in (a, b):
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.235),
            ncol=3,
            frameon=False,
            labelcolor=INK,
            columnspacing=1.35,
            handletextpad=0.55,
        )
    fig.savefig(HERE / "recovery.png", dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    chart()
