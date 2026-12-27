"""Show which one-visit dips fall outside the count cut."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parent
BLUE = "#18638d"
INK = "#142c47"
RED = "#b6401f"
GRAY = "#8198a8"
TEAL = "#08765e"
GRID = "#d8e2eb"


def run():
    e = pd.read_csv(ROOT / "events.csv.gz")
    s = pd.read_csv(ROOT / "selection.csv")
    d = e.merge(s, on=["source_id", "transit_id"], validate="one_to_one")
    d = d[d.dip_both]
    q = pd.read_csv(ROOT / "ranked.csv")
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
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.9), gridspec_kw={"width_ratios": [1.15, 1]})
    fig.subplots_adjust(left=0.085, right=0.97, top=0.74, bottom=0.22, wspace=0.50)
    fig.text(0.05, 0.916, "One deep visit in three Gaia bands", weight="bold", size=19)
    fig.text(
        0.05,
        0.858,
        "144 single dips  /  111 with seven or more G rejections  /  17 of those missed by the color-count cut",
        size=11,
    )
    a.set_title(
        "Which visits would a catalog query miss?", loc="left", size=11, weight="bold", pad=12
    )
    a.plot([0, 1], [0, 1], color=GRID, ls="--", zorder=1)
    for k, color, title in [
        ("comparison", GRAY, "Fewer G rejections"),
        ("pass", BLUE, "Counts pass"),
        ("miss", RED, "Counts miss"),
    ]:
        t = d[d.kind == k]
        a.scatter(
            t.loss,
            t[["rp_loss", "bp_loss"]].min(axis=1),
            s=29 if k != "miss" else 49,
            marker="D" if k == "miss" else "o",
            c=color,
            edgecolors="white",
            linewidth=0.45,
            alpha=0.94,
            zorder=3,
            label=title,
        )
    a.set(xlim=(0, 1), ylim=(0, 1), xlabel="G loss", ylabel="Smaller of the BP and RP losses")
    a.xaxis.set_major_formatter(PercentFormatter(1))
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.grid(color=GRID, axis="y")
    a.legend(frameon=False, loc="upper left", labelspacing=0.28, fontsize=9)
    b.set_title("Five positions with TESS coverage", loc="left", size=11, weight="bold", pad=12)
    y = np.arange(len(q))[::-1]
    b.barh(
        y,
        q.g_loss,
        color=[{"miss": RED, "pass_": BLUE, "comparison": GRAY}.get(k, BLUE) for k in q.kind],
        height=0.42,
        alpha=0.90,
        label="G",
        zorder=2,
    )
    for k, c, marker, title in [("bp", INK, "o", "BP"), ("rp", TEAL, "D", "RP")]:
        b.scatter(
            q[k + "_loss"],
            y,
            c=c,
            s=56,
            edgecolors="white",
            linewidth=0.9,
            marker=marker,
            zorder=4,
            label=title,
        )
    b.set_yticks(y, [f"{str(i)[:7]}…    S{j:02d}" for i, j in zip(q.source_id, q.sector)])
    b.set_xlim(0, 0.35)
    b.set_xticks(np.arange(0, 0.36, 0.1))
    b.xaxis.set_major_formatter(PercentFormatter(1))
    b.grid(color=GRID, axis="x")
    b.set_ylim(-0.6, len(q) - 0.1)
    b.set_xlabel("Gaia flux loss")
    b.tick_params(axis="y", length=0, pad=8)
    b.legend(
        loc="upper right", ncol=3, frameon=False, fontsize=9, columnspacing=1.1, handlelength=1
    )
    fig.text(
        0.05,
        0.071,
        "Left   The dashed line marks equal losses.     Right   Labels give the start of the Gaia DR4 source ID and the TESS sector.",
        fontsize=9,
    )
    fig.text(
        0.05,
        0.032,
        "The three bands share the same spacecraft. The right panel shows Gaia measurements at predicted TESS positions.",
        fontsize=9,
    )
    fig.savefig(ROOT / "single.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
