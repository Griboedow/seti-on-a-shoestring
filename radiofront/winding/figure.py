"""Show both stars with a training fit and why neither transferred."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from dispersion import align
from inputs import HERE, centered, load, normalize
from verify import anchor_windows

ink = "#132e49"
teal = "#007d73"
copper = "#ab5315"
grey = "#718496"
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
data = load("TPA")
delays = pd.read_csv(HERE / "shifts.csv")
scores = pd.read_csv(HERE / "anchors.csv")
fig, axes = plt.subplots(
    2, 2, figsize=(10, 5.2), gridspec_kw={"width_ratios": [1.4, 1]}
)
fig.subplots_adjust(
    left=0.085, right=0.97, bottom=0.18, top=0.77, hspace=0.58, wspace=0.31
)
for row, star in enumerate(scores.star.unique()):
    selected = scores[scores.star == star]
    p = selected.period.min()
    window = selected[selected.period == p]
    j = window.start.iloc[0]
    idx = np.flatnonzero(data["star"] == star)[0]
    shifts = delays.filter(regex="^shift_").to_numpy()[idx]
    aligned = align(data["raw"][idx], shifts)
    y, noise = centered(aligned, data["good"][idx])
    u, ok = normalize(y, noise)
    template = next(w[3] for w in anchor_windows(u, ok)[1] if w[2] == p)
    angle = np.arange(p + 1)
    view = (j + angle) % 1024
    dt = delays.tbin.iloc[idx] * 1e3
    ax = axes[row, 0]
    ax.plot(angle * dt, template[:, 2], linestyle="--", color=ink, lw=1.5, zorder=3)
    for channel, color in [(0, teal), (2, copper)]:
        ax.plot(angle * dt, u[channel, view, 2], marker="o", ms=3, color=color, lw=1.25)
    ax.set_ylim(-1.07, 1.07)
    ax.set_yticks([-1, 0, 1])
    ax.set_ylabel("V / polarized flux")
    ax.set_xlim(0, p * dt)
    ax.set_title(
        f"{star}    ·    {p} phase bins per turn",
        loc="left",
        size=10,
        fontweight="bold",
        pad=6,
    )
    if row == 1:
        ax.set_xlabel("Time from start of the fitted turn (ms)")
    ax = axes[row, 1]
    good = window.usable_bins.to_numpy() == p + 1
    colors = [teal, grey, copper, grey, copper, grey, copper, grey]
    for k, value in enumerate(window.rms.to_numpy()):
        ax.bar(
            k,
            value,
            width=0.68,
            color=colors[k] if good[k] else "white",
            edgecolor=colors[k],
            lw=0.95,
            hatch=None if good[k] else "////",
        )
    ax.axhline(0.18, color=ink, linestyle="--", lw=1.25)
    ax.set_xticks(np.arange(8))
    ax.set_xlim(-0.6, 7.6)
    ax.set_ylim(0, 0.98 if row == 0 else 0.44)
    ax.set_ylabel("RMS chord error")
    if row == 1:
        ax.set_xlabel("Subband index, low to high frequency")
fig.text(
    0.085, 0.913, "One full turn at the lowest frequency", size=12, fontweight="bold"
)
fig.text(
    0.085,
    0.86,
    "The circular component survives an arbitrary rotation of Q and U.",
    size=9,
)
fig.text(0.655, 0.913, "No second subband passed", size=12, fontweight="bold")
fig.text(0.655, 0.86, "The dashed line is the fixed 0.18 limit.", size=9)
fig.legend(
    handles=[
        Line2D([], [], color=teal, label="Fitted channel 0"),
        Line2D([], [], color=copper, label="Other training (2 at left)"),
        Line2D([], [], color=grey, label="Held-out channels"),
        Line2D([], [], color=ink, ls="--", label="Model at left / limit at right"),
        plt.Rectangle(
            (0, 0),
            1,
            1,
            facecolor="white",
            edgecolor=grey,
            hatch="////",
            label="Incomplete",
        ),
    ],
    loc="lower center",
    bbox_to_anchor=(0.5, 0.015),
    ncol=5,
    frameon=False,
    borderaxespad=0,
    handlelength=1.8,
    columnspacing=1.4,
)
fig.savefig(HERE / "turns.png", dpi=150)
