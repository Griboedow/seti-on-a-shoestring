"""Show the individual TESS frame and the far-flank measurements on the same axis."""

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from plot import BLUE, GRID, INK, RED, ROOT, TEAL, plt


def run():
    colors = LinearSegmentedColormap.from_list(
        "loss", ["#024c70", "#b1d6e5", "#f8f8f6", "#e8915c", "#972e19"]
    )
    names = pd.read_csv(ROOT / "names.csv").set_index("source_id")
    a = pd.read_csv(ROOT / "hours.csv")
    curves = pd.read_csv(ROOT / "profiles.csv")
    rows = pd.read_csv(ROOT / "blends.csv")
    coords = pd.read_csv(ROOT / "positions.csv").set_index("source_id")
    with np.load(ROOT / "difference.npz", allow_pickle=False) as h:
        images = dict(h)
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
            "axes.edgecolor": GRID,
        }
    )
    fig, axes = plt.subplots(3, 2, figsize=(11.7, 8.2), gridspec_kw={"width_ratios": [4.6, 1]})
    fig.subplots_adjust(left=0.095, right=0.974, bottom=0.168, top=0.755, hspace=0.38, wspace=0.14)
    fig.text(0.05, 0.926, "Three Gaia dips seen by TESS", weight="bold", size=20)
    fig.text(
        0.05,
        0.874,
        "The star was already dim in nearby frames. The shaded reference intervals are 10–20 hours away.",
        size=11,
    )
    fig.text(0.095, 0.805, "Missing light at the predicted position", weight="bold", size=12)
    fig.text(0.819, 0.805, "Difference image", weight="bold", size=11)
    for i, ((ax, b), k) in enumerate(
        zip(axes, [2258964167029150208, 2251955536316460160, 5480059965377428096], strict=True)
    ):
        g = curves[curves.source_id == k]
        r = next(a[(a.source_id == k) & (a["shift"] == 0)].itertuples())
        t = next(rows[(rows.source_id == k) & (rows.model == "full")].itertuples())
        coord = coords.loc[k]
        for lo, hi in [(-20, -10), (10, 20)]:
            ax.axvspan(lo, hi, color="#e7f1f8")
        ax.axhline(0, color="#9ab1bf", lw=1, ls="--")
        ax.axvline(0, ls=":", color=RED, lw=1)
        ax.scatter(
            g.hours, g.loss / r.expected * 100, s=14, facecolor=BLUE, edgecolor="none", zorder=2
        )
        ax.scatter(
            g.hours,
            g.sky_loss / r.expected * 100,
            s=14,
            facecolor="none",
            edgecolor=TEAL,
            linewidth=0.7,
            zorder=3,
        )
        p = g[g.center]
        ax.scatter(
            p.hours,
            p.loss / r.expected * 100,
            s=55,
            facecolor=RED,
            edgecolor="white",
            linewidth=0.75,
            zorder=4,
        )
        ax.scatter(
            [0], [100], s=95, facecolor="none", edgecolor=INK, marker="D", linewidth=1, zorder=5
        )
        ax.set_ylim(-65, 162)
        ax.set_xlim(-20.5, 20.5)
        ax.set_yticks([-50, 0, 50, 100, 150])
        ax.set_xticks(np.arange(-20, 21, 5))
        ax.text(
            0.015,
            0.81,
            f"TIC {names.at[k, 'tic']}",
            weight="bold",
            transform=ax.transAxes,
            fontsize=10,
        )
        ax.tick_params(length=0, pad=4, labelsize=9)
        if i != 2:
            ax.tick_params(labelbottom=False)
        image = images[f"{k}_full"]
        lo = np.max(np.abs(image[7:14, 7:14]))
        b.imshow(image, cmap=colors, origin="lower", vmin=-lo, vmax=lo, interpolation="nearest")
        b.set(xlim=(6.5, 13.5), ylim=(6.5, 13.5), xticks=[], yticks=[])
        b.scatter(
            t.target_x, t.target_y, s=100, edgecolors="black", facecolors="none", linewidths=1.1
        )
        b.scatter(coord.x, coord.y, s=65, color="#ffffff", marker="+", linewidths=1.4)
    axes[1, 0].set_ylabel("Loss as % of the Gaia prediction")
    axes[-1, 0].set_xlabel("Hours from the Gaia measurement")
    legend = [
        Line2D([], [], linestyle="none", marker=mk, color=c, markerfacecolor=fill, label=title)
        for title, mk, c, fill in [
            ("Image fit", "o", BLUE, BLUE),
            ("Sky fit", "o", TEAL, "none"),
            ("Covering frame", "o", RED, RED),
            ("Gaia prediction", "D", INK, "none"),
        ]
    ]
    fig.legend(
        handles=legend,
        loc="lower left",
        bbox_to_anchor=(0.04, 0.061),
        ncol=4,
        frameon=False,
        fontsize=9,
    )
    fig.text(
        0.052,
        0.031,
        "Right   Red marks a loss. Each 7 × 7 pixel image has its own scale. The circle marks the target and the plus marks its closest TIC neighbor.",
        size=9,
    )
    fig.savefig(ROOT / "matches.png", dpi=166, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
