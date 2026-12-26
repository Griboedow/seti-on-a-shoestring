"""Show the individual pulse profiles and the fixed-lag transfer test."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
score = pd.read_csv(HERE / "scores.csv")
with np.load(HERE / "profiles.npz") as f:
    data = f["profiles"]
ink = "#1e3346"
blue = "#006993"
red = "#bd4529"
gray = "#647788"
plt.rcParams.update(
    {
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#b9c9d5",
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
    }
)
fig, axs = plt.subplots(2, 3, figsize=(12, 6.6), sharex=True, sharey="row")
fig.subplots_adjust(
    left=0.085, right=0.97, top=0.78, bottom=0.15, hspace=0.22, wspace=0.13
)
fig.text(
    0.065,
    0.925,
    "The 40 s offset did not predict later interpulses",
    fontsize=19,
    weight="bold",
)
fig.text(
    0.066,
    0.87,
    "Solid curves show the main pulse. Dashed curves show the interpulse about 3.2 hours later.",
    fontsize=12,
)
x = (np.arange(44) - 21.5) * 10
for i, (date, key) in enumerate(
    zip(
        ("6 Feb  ·  ASKAP", "15 Mar  ·  ASKAP", "29 Apr  ·  ATCA"),
        ("Feb_ASKAP", "Mar_ASKAP", "Apr_ATCA"),
    )
):
    ax = axs[0, i]
    ax.set_title(date, loc="left", fontsize=12, weight="bold", pad=10)
    ax.set_ylim(-0.083, 1.24)
    for k, color, style in [(0, blue, "-"), (1, red, "--")]:
        z = data[i, 0, k, :, 4:-4] - np.nanmedian(data[i, 1, k], axis=-1, keepdims=True)
        profile = z.mean(axis=0)
        ax.plot(x, profile / np.nanmax(profile), lw=1.9, ls=style, color=color)
    ax.text(
        0.02,
        0.88,
        "Development" if i == 0 else "Validation",
        color=gray,
        fontsize=10,
        transform=ax.transAxes,
    )
    ax.set_xlim(-220, 220)
    ax.axhline(0, color="#abc1cb", lw=0.8, zorder=-2)
    ax.grid(axis="y", lw=0.65, color="#e1e8ed")
    ax = axs[1, i]
    ax.set_ylim(-0.86, 0.52)
    ax.grid(axis="y", lw=0.65, color="#e1e8ed")
    ax.axhline(0.3, ls="--", color=gray, lw=1)
    if i == 0:
        ax.axvspan(-40, 40, color="#e9f1f7", zorder=-1)
        ax.text(-210, 0.347, "Required score", color=gray, fontsize=9)
    ax.plot(score.lag_s, score[key], color=ink, lw=1.4)
    ax.axvline(40, color=red, lw=1.3, alpha=0.72)
    y = float(score.loc[score.lag_s == 40, key].iloc[0])
    ax.plot(40, y, marker="o", color=red, ms=7)
    ax.text(52, 0.352, f"{y:+.3f}", color=red, weight="bold")
    ax.set_xticks(np.arange(-200, 201, 100))
axs[0, 0].set_ylabel("Relative intensity")
axs[1, 0].set_ylabel("Complementarity score")
fig.text(
    0.085, 0.04, "Top    Seconds from each published arrival", fontsize=10, color=gray
)
fig.text(
    0.56,
    0.04,
    "Bottom    Interpulse shift (s)     |     Fixed shift +40 s",
    fontsize=10,
    color=gray,
)
fig.savefig(HERE / "profiles.png", dpi=140)
