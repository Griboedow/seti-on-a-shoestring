"""Plot the measured timing shifts and the separate orbital-shape sensitivity tests."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from inputs import ROOT
from propagate import LC

INK = "#152d45"
TEAL = "#007571"
ORANGE = "#b64a19"
GREY = "#597083"
plt.rcParams.update(
    {
        "font.size": 10.2,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#b3c0c9",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "legend.frameon": False,
        "axes.titleweight": "bold",
        "xtick.color": INK,
        "ytick.color": INK,
    }
)


def chart():
    v = pd.read_csv(ROOT / "examples.csv")
    q = pd.read_csv(ROOT / "summary.csv").set_index(["sample", "measure"])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.7, 4.7))
    fig.subplots_adjust(left=0.077, right=0.985, wspace=0.50, top=0.75, bottom=0.18)
    fig.text(
        0.028,
        0.923,
        "How much can a predicted departure move?",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.028,
        0.84,
        "Three-cadence windows   /   Kepler Q0–8   /   Catalog timing and orbital calculations only",
        fontsize=11,
        color=GREY,
    )
    ax.set_title("A   Shifts from observed transit times", loc="left", pad=11)
    ax.axhspan(-LC, LC, color="#c8e9de", alpha=0.7, label="Within one cadence")
    ax.axhline(0, color=TEAL, lw=0.6)
    for k, color, title in [
        ("Kepler-210 b", TEAL, "Kepler-210 b → c"),
        ("Kepler-9 b", ORANGE, "Kepler-9 b → c"),
    ]:
        g = v[v.origin == k]
        ax.scatter(
            g.departure,
            g.smooth_departure,
            s=29 if color == ORANGE else 12,
            alpha=0.84,
            color=color,
            label=title,
            zorder=3,
            linewidths=0.2,
            edgecolor="white",
        )
        if color == ORANGE:
            ax.plot(g.departure, g.smooth_departure, color=color, lw=1, alpha=0.65)
    ax.set_yscale("symlog", linthresh=60, linscale=0.65)
    ticks = [-120, -60, 0, 60, 120, 300, 600, 1200]
    ax.set_yticks(ticks, labels=[str(k).replace("-", "−") for k in ticks])
    ax.minorticks_off()
    ax.grid(axis="y", alpha=0.18)
    ax.set(
        xlabel="Scheduled departure (BKJD)",
        ylabel="Departure shift (minutes)",
        xlim=(113, 810),
        ylim=(-172, 1750),
    )
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.51, -0.22),
        ncol=3,
        fontsize=8.2,
        handletextpad=0.3,
        columnspacing=0.8,
    )
    bx.set_title("B   Pairs missed in separate tests", loc="left", pad=11)
    rows = [
        ("supported", "raw_miss", "Direct interpolation"),
        ("supported", "smooth_miss", "Smoothed timings"),
        ("supported", "smooth_noise_miss", "Noise in smooth fit"),
        ("early", "e001_miss", "e = 0.001"),
        ("early", "angle01_miss", "e = 0.01, fixed time"),
        ("early", "e01_miss", "e = 0.01, varying time"),
    ]
    y = [5.5, 4.5, 3.5, 2, 1, 0]
    for j, (group, metric, name) in enumerate(rows):
        xx = q.loc[(group, metric)]
        yy = y[j]
        a = 100 * xx.opportunity_mean
        b = 100 * xx.direction_mean
        bx.plot([a, b], [yy, yy], color="#acc0cd", lw=2, zorder=1)
        bx.scatter(a, yy, c=TEAL, s=46, zorder=3, label="Equal trips" if j == 0 else "")
        bx.scatter(
            b,
            yy,
            marker="D",
            c=ORANGE,
            s=35,
            zorder=3,
            label="Equal directions" if j == 0 else "",
        )
    bx.axhline(2.75, c="#c0cdd3", lw=1, ls="--")
    bx.set_yticks(y, labels=[k[-1] for k in rows], fontsize=9.6)
    bx.set(
        xlim=(-2, 83),
        xticks=[0, 20, 40, 60, 80],
        ylim=(-0.53, 6.03),
        xlabel="At least one pulse outside the window (%)",
    )
    bx.grid(axis="x", alpha=0.22)
    bx.tick_params(axis="y", length=0, pad=7)
    bx.spines["left"].set_visible(False)
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=8.8)
    fig.savefig(ROOT / "timing.png", dpi=175, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


if __name__ == "__main__":
    chart()
