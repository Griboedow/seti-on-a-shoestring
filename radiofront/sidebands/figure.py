"""Illustrate a fixed channel displacement and the calibrated population comparison."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from search import HERE, inject, narrow, test

raw = np.load(HERE / "profiles.npz")["traces"].astype(float)[6:, :2]
pages = np.arange(7, 7 + len(raw))
keep, scores, a = narrow(raw)
out, table, null = test(pages[keep], scores, detail=True)
selected = raw[keep]
example = inject(selected, a, np.full(len(table), 24.0), 0.75)
ink = "#172d46"
teal = "#00847c"
copper = "#b25816"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#bed0db",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9,
    }
)
fig = plt.figure(figsize=(10.8, 4.2))
grid = fig.add_gridspec(
    2,
    2,
    left=0.075,
    right=0.975,
    bottom=0.18,
    top=0.8,
    wspace=0.31,
    hspace=0.22,
    width_ratios=(1.34, 1),
)
for band in range(2):
    ax = fig.add_subplot(grid[band, 0])
    index = np.flatnonzero(a["ok"])[band]
    k = a["peak"][index]
    noise = a["noise"][index]
    y = a["y"][index]
    x = np.arange(len(y)) - k
    z = y + np.nan_to_num(example[0, band] - selected[0, band])
    crop = abs(x) <= 34
    for side in (-1, 1):
        ax.axvspan(side * 24 - 1.6, side * 24 + 1.6, color=teal, alpha=0.12, lw=0)
        if band:
            ax.axvline(side * 27, color=copper, ls=":", lw=1.5)
    ax.step(x[crop], z[crop] / noise, where="mid", color=teal, lw=1.7)
    ax.step(x[crop], y[crop] / noise, where="mid", color=ink, lw=1.0)
    ax.set_xlim(-34, 34)
    ax.set_ylim(-3, 8)
    ax.set_ylabel("84 GHz" if not band else "95 GHz")
    ax.set_yticks([0, 4, 8])
    ax.set_xticks([-30, -20, -10, 0, 10, 20, 30])
    if not band:
        ax.tick_params(labelbottom=False)
    else:
        ax.set_xlabel("Channel offset from the line peak")
    ax.text(
        0,
        7,
        "core clipped",
        ha="center",
        va="top",
        fontsize=8,
        bbox={
            "boxstyle": "round,pad=0.2",
            "facecolor": "white",
            "alpha": 0.88,
            "edgecolor": "none",
        },
    )
ax = fig.add_subplot(grid[:, 1])
ax.hist(null[1:], bins=33, color="#bed0db", linewidth=0.6, edgecolor="white")
ax.axvline(out["d"], color=copper, lw=2)
ax.text(
    0.63,
    0.91,
    f"Observed {out['d']:+.2f}\np = {out['p']:.3f}",
    va="top",
    transform=ax.transAxes,
    color=copper,
    fontweight="bold",
)
ax.set_xlabel("Sum of fixed-MHz minus fixed-velocity scores")
ax.set_ylabel("Permutations")
fig.text(
    0.075, 0.916, "Simulated sidebands on one measured pair", size=12, fontweight="bold"
)
fig.text(
    0.075,
    0.858,
    "Appendix p. 10 in noise units, with β = 0.75 rad at ±24 channels",
    size=9,
)
fig.text(0.65, 0.916, "All 89 observed pairs", size=12, fontweight="bold")
fig.text(0.65, 0.858, "Offsets transferred between nearby pages", size=9)
fig.legend(
    handles=[
        Line2D([], [], color=ink, label="Observed"),
        Line2D([], [], color=teal, label="Injected"),
        Line2D([], [], color=copper, ls=":", label="Equal velocity"),
    ],
    loc="lower left",
    bbox_to_anchor=(0.075, 0.01),
    ncol=3,
    frameon=False,
    borderaxespad=0,
)
fig.savefig(HERE / "transfer.png", dpi=150)
