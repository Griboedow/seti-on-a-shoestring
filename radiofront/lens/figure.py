"""Plot the measured two-way rank scores and conditional lens recoveries."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
dark = "#1e3549"
blue = "#086880"
copper = "#ac471e"
gray = "#a8b7c1"
plt.rcParams.update(
    {
        "text.color": dark,
        "axes.labelcolor": dark,
        "xtick.color": dark,
        "ytick.color": dark,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": gray,
        "font.size": 10,
    }
)
fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7))
fig.subplots_adjust(left=0.085, right=0.97, bottom=0.23, top=0.75, wspace=0.31)
fig.text(
    0.04,
    0.905,
    "Can a moving plasma screen hide the light it focuses?",
    weight="bold",
    size=17,
)
fig.text(
    0.04,
    0.835,
    "No reversal reached both thresholds. Simulated screens were visible on only two pulsars.",
    size=11.2,
)
r = pd.read_csv(HERE / "results.csv")
dm = (r.dm1 > 0) & (r.dm2 > 0) & ((r.dm1 + r.dm2) >= 0.4)
x = (r.low_to_high1 + r.low_to_high2) / 2
y = (r.high_to_low1 + r.high_to_low2) / 2
left.fill_between([0.25, 0.44], 0.25, 0.45, color="#ddebe4")
left.text(0.345, 0.34, "required", ha="center", color="#205a47", size=9)
left.axhline(0, color=gray, lw=0.7)
left.axvline(0, color=gray, lw=0.7)
for mask, label, color in [(~dm, "Other pairs", gray), (dm, "DM curves agree", blue)]:
    left.scatter(x[mask], y[mask], color=color, s=32, label=label, zorder=3)
left.set(
    xlim=(-0.34, 0.44),
    ylim=(-0.47, 0.45),
    xlabel="Low band DM predicts high band flux",
    ylabel="High band DM predicts low band flux",
)
left.set_title(
    "42 pairs of receivers on 40 pulsars", loc="left", size=12, weight="bold"
)
left.legend(loc="upper left", frameon=False, fontsize=9)
d = pd.read_csv(HERE / "recovery.csv")
d = d[d.quarter == 0]
for star, pair, style, color, name in [
    ("B1937+21", "A1500", "o-", blue, "B1937+21 at Arecibo"),
    ("B1937+21", "G820", "s--", blue, "B1937+21 at Green Bank"),
    ("J1600-3053", "G820", "D-", copper, "J1600−3053 at Green Bank"),
]:
    curve = d[(d.star == star) & (d.pair == pair)]
    right.plot(
        curve.gamma,
        100 * curve["pass"] / curve.trials,
        style,
        lw=2,
        ms=5,
        color=color,
        label=name,
    )
right.plot([0, 4], [0, 0], color=gray, lw=1.5, label="39 remaining pairs")
right.set(
    xlim=(-0.1, 4.15),
    ylim=(-4, 105),
    xticks=[0, 0.5, 1, 2, 3, 4],
    yticks=np.arange(0, 101, 20),
    ylabel="Reversals recovered (%)",
    xlabel="Opacity coefficient γ in the lower band",
)
right.set_title("Simulations at fixed sampling", loc="left", size=12, weight="bold")
right.legend(loc="center right", bbox_to_anchor=(1, 0.64), frameon=False, fontsize=8.5)
fig.text(
    0.04,
    0.047,
    "Left scores are sign-reversed rank correlations. Right curves assume dimming leaves all visits measurable.",
    fontsize=10,
    color="#435d70",
)
fig.savefig(HERE / "lens.png", dpi=145)
