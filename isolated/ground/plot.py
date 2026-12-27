"""Show the locked phases, raw losses and the independent times."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
TEAL, ORANGE, PURPLE, BLUE = "#007970", "#bf5210", "#7651a9", "#173e78"
DARK = "#172d44"
FILL = "#e2eaf5"


def folded(t, clock):
    k = (t - clock.epoch) / clock.period
    return (k - np.rint(k)) * clock.period * 24


def draw():
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": DARK,
            "axes.labelcolor": DARK,
            "xtick.color": DARK,
            "ytick.color": DARK,
            "axes.edgecolor": "#718293",
        }
    )
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.6), gridspec_kw={"width_ratios": [1.48, 1, 1]})
    fig.subplots_adjust(left=0.07, right=0.985, bottom=0.15, top=0.81, hspace=0.40, wspace=0.22)
    sec = pd.read_csv(ROOT / "secondary.csv")
    timings = pd.read_csv(ROOT / "test.csv")
    for i, b in enumerate(sec.itertuples()):
        tic = b.tic
        data = pd.read_csv(ROOT / f"ztf_{tic}.csv.gz").query('state=="used"')
        a = pd.read_csv(ROOT / f"forecast_{tic}.csv").iloc[0]
        comp = timings[(timings.tic == tic) & (timings["rank"] == 1)].set_index("measurement").hours
        t = data.bjd.to_numpy()
        phi = ((t - a.epoch) / a.period + 0.08) % 1 - 0.08
        windows = [phi, folded(t, a), folded(t, b)]
        span = [10, 5][i]
        titles = [
            f"TIC {tic}   /   {a.period:.5f} d",
            "Primary",
            f"Secondary   /   phase {b.phase:.3f}",
        ]
        for j, (panel, x) in enumerate(zip(ax[i], windows)):
            panel.set_title(titles[j], loc="left", fontsize=11, weight=700, color=DARK, pad=8)
            panel.set_axisbelow(True)
            panel.grid(axis="y", color="#d9e1eb", lw=0.6)
            panel.spines[["top", "right"]].set_visible(False)
            panel.tick_params(length=3)
            if j:
                clock = [a, b][j - 1]
                width = clock.duration * 12
                panel.axvspan(-width, width, color=FILL, zorder=-2)
                panel.set_xlim(-span, span)
                panel.set_ylim(
                    ([26, 26] if i == 0 else [37, 14])[j - 1], -8 if i == 0 or j == 1 else -6
                )
                panel.set_xticks(np.arange(-span, span + 0.01, span / 2))
                if j == 1:
                    panel.axvline(comp.gaia, color=PURPLE, lw=1.6, zorder=1)
                    panel.axvline(comp.tess_epoch, color=BLUE, lw=1.6, ls="--", zorder=1)
            else:
                panel.set_xlim(-0.08, 0.92)
                panel.set_ylim(59 if i == 0 else 37, -11)
                panel.set_ylabel("ZTF flux loss (%)")
                for c, w in [(0, a.duration), (b.phase, b.duration)]:
                    panel.axvspan(
                        c - w / (2 * a.period), c + w / (2 * a.period), color=FILL, zorder=-2
                    )
            for color, tint in [("g", TEAL), ("r", ORANGE)]:
                take = data.band.to_numpy() == color
                panel.scatter(
                    x[take],
                    100 * data.loss.to_numpy()[take],
                    color=tint,
                    s=25 if j else 9,
                    alpha=0.87 if j else 0.52,
                    lw=0.3 if j else 0,
                    edgecolors="white",
                    zorder=3,
                )
            if i == 1:
                panel.set_xlabel("ZTF phase" if j == 0 else "Hours from forecast")
        if i == 0:
            ax[0, 0].annotate(
                "One anomalous pair",
                xy=(0.6391, 50),
                xytext=(0.02, 46),
                arrowprops={"arrowstyle": "->", "color": DARK},
                fontsize=9,
            )
    fig.text(0.067, 0.941, "Two eclipse sequences in each ZTF light curve", fontsize=17, weight=700)
    fig.legend(
        handles=[
            Line2D([], [], color=tint, marker="o", ls="", label=f"ZTF {key}")
            for key, tint in [("g", TEAL), ("r", ORANGE)]
        ]
        + [
            Patch(facecolor=FILL, label="Fixed ZTF window"),
            Line2D([], [], color=PURPLE, label="Gaia visit"),
            Line2D([], [], color=BLUE, ls="--", label="Independent TESS epoch"),
        ],
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(0.058, 0.93),
        ncol=5,
        handletextpad=0.6,
        columnspacing=2,
    )
    fig.text(
        0.069,
        0.029,
        "Each point is one retained exposure. Lines show space timings projected onto the primary ZTF fold. Deeper losses lie lower.",
        fontsize=9,
    )
    fig.savefig(ROOT / "phase.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    draw()
