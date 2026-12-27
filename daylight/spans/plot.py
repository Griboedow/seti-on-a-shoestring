"""Show the paired two-hour decisions and the disputed sector 20 baseline."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated" / "baseline"
SPECIAL = 2253088376890879488
INK = "#162839"
COLORS = ["#e9f1f3", "#b2bfc9", "#007b6e", "#f4ce90"]
LABELS = ["Clear return level", "Indeterminate", "Both low", "Missing"]


def plot():
    p = pd.read_csv(ROOT / "profiles.csv")
    events = pd.read_csv(ROOT / "events.csv")
    tic = pd.read_csv(OLD / "names.csv").set_index("source_id").tic
    keys = list(events[events["mode"] == "segment"].sort_values("state", kind="stable").source_id)
    plt.rcParams.update(
        {
            "font.size": 11,
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.bottom": False,
            "axes.spines.left": False,
        }
    )
    fig = plt.figure(figsize=(11.8, 8.2))
    fig.text(0.05, 0.94, "One apparent four-day loss changes sign", weight="bold", fontsize=19)
    fig.text(
        0.05, 0.902, "The same TESS measurements, with two choices of reference light", fontsize=12
    )
    icons = [Patch(facecolor=c, label=k) for c, k in zip(COLORS, LABELS)]
    fig.legend(handles=icons, loc="center left", bbox_to_anchor=(0.04, 0.85), ncol=4, frameon=False)
    for i, (mode, name) in enumerate(
        [("sector", "Full sector"), ("segment", "Same observing segment")]
    ):
        x = 0.155 + i * 0.418
        q = p[p["mode"] == mode].copy()
        q["color"] = np.select([q.n < 3, q.clear, q.low], [3, 0, 2], default=1)
        a = fig.add_axes([x, 0.495, 0.39, 0.273])
        img = q.pivot(index="source_id", columns="hours", values="color").loc[keys].to_numpy()
        a.imshow(
            img,
            aspect="auto",
            cmap=ListedColormap(COLORS),
            interpolation="nearest",
            vmin=0,
            vmax=3,
            extent=[-73, 73, 10.5, -0.5],
        )
        a.set_yticks(range(11), [str(int(tic.loc[k])) if not i else "" for k in keys])
        for row in np.arange(0.5, 11):
            a.axhline(row, color="white", lw=1.5)
        for t in [-24, 0, 24]:
            a.axvline(t, color=INK, lw=0.6, ls="--", alpha=0.7)
        a.tick_params(length=0, pad=5)
        a.set_title(name, loc="left", weight="bold", fontsize=13, pad=10)
        if not i:
            a.set_ylabel("TIC")
            a.get_yticklabels()[keys.index(SPECIAL)].set_weight("bold")
        a.set_xticks(np.arange(-72, 73, 24))
        a.set_xlabel("Hours from Gaia")
        b = fig.add_axes([x, 0.09, 0.39, 0.228])
        b.axhline(0.5, ls="--", color=INK, lw=1)
        b.axvline(0, color=INK, lw=0.6, ls=":")
        star = q[q.source_id == SPECIAL]
        for field, color in [("simple", "#995018"), ("fitted", "#2957a0")]:
            b.plot(star.hours, star[field], lw=2.2, color=color)
        b.set_ylim(-9, 8)
        b.set_xlim(-73, 73)
        b.set_yticks([-8, -4, 0, 4, 8])
        b.set_xticks(np.arange(-72, 73, 24))
        b.tick_params(length=0, pad=5)
        b.grid(axis="y", color="#d6e0e6", lw=0.6)
        b.set_xlabel("Hours from Gaia")
        if not i:
            b.set_ylabel("Loss / predicted loss")
    fig.text(0.05, 0.373, "TIC 233618579", fontsize=14, weight="bold")
    fig.text(0.265, 0.373, "Median sky", color="#995018", weight="bold")
    fig.text(0.414, 0.373, "Fitted sky", color="#2957a0", weight="bold")
    fig.text(0.573, 0.373, "Dashed line at half the predicted loss")
    fig.savefig(ROOT / "span.png", dpi=140, facecolor="white")


if __name__ == "__main__":
    plot()
