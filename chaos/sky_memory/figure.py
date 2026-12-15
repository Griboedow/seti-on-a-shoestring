"""Illustrate the matched daily pairs, retaining signed hard rates."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from monitor import HERE

data = pd.read_csv(HERE / "decisions.csv")
fig, axes = plt.subplots(1, 3, figsize=(11.8, 4.5))
fig.patch.set_facecolor("#faf9f5")
fig.subplots_adjust(left=.065, right=.985, top=.745, bottom=.22, wspace=.34)
colors = ["#027c79", "#b94118"]
for ax, inst, event in zip(axes, ["C", "C", "BAT"], [2007, 2010, 2010]):
    df = data[(data.days == 1) & (data.instrument == inst) & (data.year == event)]
    ax.set_facecolor("#faf9f5")
    for _, pair in df.groupby("pair"):
        ax.plot(pair.B, pair.H, color="#b9c1c1", lw=1.1, zorder=1)
    for k, glyph in enumerate(["o", "^"]):
        sel = df[df.early == k]
        ax.scatter(sel.B, sel.H, s=39, c=colors[k], marker=glyph,
                   linewidth=.65, edgecolors="white", zorder=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#aeb6b8")
    ax.grid(axis="y", alpha=.28, lw=.6)
    ax.margins(.08, .10)
    ax.set_title(f"{event}     " + ("RXTE / ASM C" if inst=="C" else "Swift / BAT"),
                 loc="left", fontsize=11, weight="bold", color="#163a49", pad=10)
    ax.set_xlabel("ASM B  (counts / s)", fontsize=9)
    ax.set_ylabel("Hard rate  (counts / s)" if inst == "C" else "Hard rate  (counts / cm² / s)", fontsize=9)
    ax.tick_params(labelsize=8, length=3)
fig.text(.065, .91, "GX 339−4 had a harder spectrum before the peak at comparable brightness",
         size=15, color="#163a49", weight="bold")
fig.text(.065, .845, "Daily sampling check   •   Each line joins a matched pair. The two 2010 panels share the same eight pairs.",
         fontsize=10, color="#425762")
legend = [Line2D([], [], marker=g, color=c, ls="", markersize=7, label=name)
          for g, c, name in [("^", colors[1], "Before peak"), ("o", colors[0], "After peak")]]
fig.legend(handles=legend, frameon=False, loc="lower left", bbox_to_anchor=(.05, .025), ncol=2, fontsize=9)
fig.text(.985, .067, "RXTE/ASM definitive colors and Swift/BAT transient monitor", ha="right", fontsize=8, color="#546671")
fig.savefig(HERE / "matched.png", dpi=150)
