"""Show which forecasts missed and what hindsight could recover."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ink = "#162f47"
teal = "#007972"
copper = "#ad4a18"
grey = "#64798a"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#bfced6",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9,
    }
)
pred = pd.read_csv(HERE / "predictions.csv")
upper = pd.read_csv(HERE / "coverage.csv")
upper = upper[upper.tolerance == 0.4]
fig, (left, right) = plt.subplots(
    1, 2, figsize=(10.5, 4.7), gridspec_kw={"width_ratios": [1.2, 1]}
)
fig.subplots_adjust(left=0.085, right=0.97, bottom=0.22, top=0.75, wspace=0.42)
fig.text(
    0.085,
    0.91,
    "No later water maser peak matched both forecasts",
    size=14,
    weight="bold",
)
fig.text(
    0.085,
    0.84,
    "WX Serpentis    ·    22 GHz    ·    The shaded box allows 0.4 km/s in velocity and a factor 1.5 in peak flux.",
    size=10,
)
left.set_title("B2 predicts R1", loc="left", weight="bold", size=10, pad=9)
left.axhline(1, lw=0.8, color="#acbdca", ls="--", zorder=-1)
left.axvline(0, lw=0.8, color="#acbdca", ls="--", zorder=-1)
left.fill_between([-0.4, 0.4], 1 / 1.5, 1.5, color="#d1ede9", ec=teal, lw=1)
for test in (False, True):
    d = pred[pred.test == test]
    left.scatter(
        d.v_R1 - d.prediction_v,
        d.flux_R1 / d.prediction_flux,
        marker="D" if test else "o",
        s=30 if test else 23,
        linewidth=0.6,
        facecolor=copper if test else "#98adbf",
        edgecolor="white",
        label=f"Later ({len(d)})" if test else f"Fit ({len(d)})",
    )
left.set_xlim(-1.28, 1.28)
left.set_yscale("log")
left.set_ylim(0.022, 40)
left.set_yticks(
    [0.03, 0.1, 0.3, 1, 3, 10, 30], ["0.03", "0.1", "0.3", "1", "3", "10", "30"]
)
left.set_ylabel("Measured flux / forecast")
left.set_xlabel("Measured minus forecast velocity (km/s)")
left.legend(frameon=False, loc="lower right", handletextpad=0.1, fontsize=8)
right.set_title(
    "Best fit allowing full hindsight", loc="left", weight="bold", size=10, pad=9
)
index = np.array([2, 1, 0])
right.axvline(0.75, lw=1.1, color=grey, ls="--")
right.text(
    0.75,
    2.38,
    "75%",
    color=grey,
    ha="center",
    va="bottom",
    size=8,
    backgroundcolor="white",
)
for col, color, dy, label in [
    ("velocity_max", "#96acbf", 0.14, "Velocity"),
    ("joint_max", teal, -0.14, "Both"),
]:
    frac = upper[col] / upper.dates
    right.barh(index + dy, frac, height=0.24, color=color, label=label)
    for x, y, n, total in zip(frac, index + dy, upper[col], upper.dates, strict=True):
        right.text(x + 0.023, y, f"{n}/{total}", va="center", size=8)
right.set_ylim(-0.5, 2.6)
right.set_xlim(0, 1.2)
right.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "25", "50", "75", "100"])
right.set_yticks(index, ["B2 → R1", "B2 → either red", "Any blue\n→ either red"])
right.set_xlabel("Maximum matched dates (%)")
right.legend(loc="lower right", frameon=False, fontsize=8)
fig.text(
    0.085,
    0.044,
    "Left, the first 25 epochs set the forecast. Right, the later epochs set both the gain and the frequency drift.",
    color=grey,
)
fig.savefig(HERE / "copy.png", dpi=150)
