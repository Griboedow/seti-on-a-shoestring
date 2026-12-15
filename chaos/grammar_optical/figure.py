"""Render the stellar confounders from the archived reductions."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INK, TEAL, ORANGE, GRAY = "#192f47", "#00766d", "#bf542b", "#586e83"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": GRAY, "ytick.color": GRAY, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False,
                     "axes.edgecolor": "#c0cad1", "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.titlepad": 13, "axes.titlesize": 12})

trace = pd.read_csv(HERE/"beta_trace.csv")
modes = pd.read_csv(HERE/"additional_modes.csv")
transits = pd.read_csv(HERE/"wasp.csv")
fig = plt.figure(figsize=(11.4, 6.7))
gs = fig.add_gridspec(2, 2, left=.08, right=.97, top=.80, bottom=.13, hspace=.65, wspace=.28)
fig.text(.032, .94, "When starlight looks like a code", fontsize=20, weight="bold")
fig.text(.033, .898, "TESS two-minute photometry    /    Fixed prediction tables    /    Higher scores indicate more predictable brightness",
         color=GRAY, fontsize=11)
top, left, right = fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
for ax in (top, left, right):
    ax.grid(axis="y", color="#e2e8ed", lw=.85)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=5)
top.plot(trace.hour, trace.observed, color=INK, marker="o", markersize=3.1, lw=1.1, label="Observed")
top.plot(trace.hour, trace.fit, color=ORANGE, lw=1.9, label="12 published frequencies")
top.set(xlim=(0, 4), xticks=np.arange(5), ylabel="Flux change (‰)", xlabel="Hours since first good exposure")
top.set_title("β Pictoris    /    Sector 87")
top.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncol=2, frameon=False, handlelength=2.7)
for ax in (left, right):
    ax.axhline(.025, color=GRAY, linestyle=(0, (3, 3)), lw=1)
    ax.set_ylabel("Margin (bits per prediction)")
left.set_title("β Pictoris    /    Subtracting pulsations")
for i, (name, label, col) in enumerate([("observed", "Observed", INK), ("12", "Remove 12", ORANGE),
                                         ("54", "Remove 54", TEAL)]):
    z = modes.loc[modes.removed == name]
    left.scatter(np.arange(3)+.18*(i-1), z.margin, color=col, s=48, label=label, zorder=3)
left.set(xticks=range(3), xticklabels=["Sector 4", "Sector 34", "Sector 87"], xlim=(-.48, 2.48),
         yticks=[-.5, 0, .5, 1], ylim=(-.82, 1.12))
right.set_title("WASP-18    /    Masking transit windows")
for name, label, col, mark in [("shift", "Shifted masks", "#93a9be", "_"), ("full", "Observed", INK, "o"),
                               ("primary", "Transit mask", TEAL, "o")]:
    z = transits[transits["mask"].str.startswith(name)]
    right.scatter(z.sector.astype(str), z.margin, color=col, marker=mark,
                  s=70 if mark == "_" else 38, label=label, zorder=3, linewidths=1.25)
right.set(xlim=(-.45, 5.45), ylim=(-.075, .12), yticks=[-.05, 0, .05, .1])
for ax in (left, right):
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.17), ncol=3, frameon=False,
              fontsize=9, columnspacing=1.2, handletextpad=.3)
fig.text(.5, .012, "Horizontal dashed lines mark the 0.025-bit cut.  Sector numbers run left to right.  The two panels use different scales.",
         fontsize=9, ha="center", color=GRAY)
fig.savefig(HERE/"starlight.png", dpi=150)
