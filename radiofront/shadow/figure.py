"""Geometry and measured shadow depth at the known orbital phases."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle
from matplotlib.ticker import FixedLocator, FuncFormatter

HERE = Path(__file__).resolve().parent
models = pd.read_csv(HERE / "geometry.csv")
data = pd.read_csv(HERE / "matches.csv").query('case=="primary"')
ratios = data.groupby(["star", "high", "group"]).median_mjy.apply(
    lambda v: v.iloc[0] / v.iloc[1:].median()
)
ink = "#22384c"
muted = "#516579"
colors = ["#126a85", "#b34826"]
plt.rcParams.update(
    {
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#b9c9d5",
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": muted,
        "ytick.color": muted,
    }
)
fig = plt.figure(figsize=(12, 6.6))
fig.text(
    0.065,
    0.925,
    "Where a companion could cast a radio shadow",
    fontsize=17,
    weight="bold",
)
fig.text(
    0.065,
    0.87,
    "No system lost half its typical radio flux in both bands at conjunction.",
    fontsize=13,
)
for i, g in models.iterrows():
    ax = fig.add_axes([0.09 + 0.224 * i, 0.55, 0.202, 0.24])
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.08, 1.08)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(g.star, fontsize=12, weight="bold")
    ax.add_patch(Circle((0, 0), 1, facecolor="#d6e8ed", edgecolor="#6592a3", lw=1))
    ax.scatter(0, 0, marker="o", color=ink, s=40)
    x = np.arange(-1.45, 1.46, 0.01)
    y = g.impact_km / g.radius_km * np.sqrt(1 - (x * g.radius_ratio) ** 2)
    ax.plot(x, y, color=colors[1], lw=2)
    ax.text(0, -0.55, f"{g.transit_h:.1f} h", ha="center", weight="bold", fontsize=11)
fig.text(
    0.5,
    0.492,
    "The line traces the pulsar behind the model disk. Disk radii are normalized. Hours give the crossing time.",
    ha="center",
    fontsize=10,
    color=muted,
)
ax = fig.add_axes([0.079, 0.145, 0.896, 0.285])
ax.set_yscale("log")
ax.set_ylim(0.17, 10)
ax.set_xlim(-0.5, 3.5)
ax.set_xticks(range(4), models.star)
ax.yaxis.set_major_locator(FixedLocator([0.25, 0.5, 1, 2, 4, 8]))
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
ax.set_ylabel("Flux / comparison")
ax.axhspan(0.17, 0.5, color="#ece9e6")
ax.axhline(1, lw=1, color="#8da1aa", ls="--")
for i, g in models.iterrows():
    for k in (0, 1):
        v = ratios[g.star, k].sort_values().values
        x = i + (k - 0.5) * 0.406
        ax.scatter(
            x + np.linspace(-0.105, 0.105, len(v)), v, s=24, color=colors[k], alpha=0.73
        )
        ax.plot([x - 0.135, x + 0.135], [np.median(v)] * 2, color=colors[k], lw=3)
    if i:
        ax.axvline(i - 0.5, lw=0.6, color="#ccc")
for j, txt in enumerate(["430 or 820 MHz", "L band"]):
    fig.text(0.10 + 0.2 * j, 0.038, txt, color=colors[j], weight="bold")
fig.text(
    0.49,
    0.038,
    "Dots mark passages. Bars show medians. Shading marks ≥50% loss.",
    color=muted,
    fontsize=10,
)
fig.savefig(HERE / "shadow.png", dpi=140)
