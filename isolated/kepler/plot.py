"""Show the shared K2 event, centroid motion and the independent TESS prediction."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sources import ROOT

INK = "#172d44"
MUTED = "#536b7d"
GRID = "#dae2e9"
K2 = "#af4323"
BLUE = "#23638b"
GREEN = "#007971"
plt.rcParams.update(
    {
        "text.color": INK,
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": GRID,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.labelcolor": MUTED,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.axisbelow": True,
    }
)

d = pd.read_csv(ROOT / "coarse.csv.gz")
d["offset"] = np.hypot(d.delta_x, d.delta_y)
d["dt"] = d.cad - 168205
d = d[d.dt.between(-17, 9)]
c = d[d.dt == 0]
center = c.depth.notna().sum()
fig = plt.figure(figsize=(11.5, 10.2))
fig.text(0.083, 0.95, "A shared drop at the end of a pointing gap", weight="bold", size=19)
fig.text(
    0.083,
    0.911,
    "K2 campaign 19   /   Cadence 168205   /   BJD 2458378.969   /   22 quiet stars on the TESS list",
    size=11,
    color=MUTED,
)
top = fig.add_axes([0.086, 0.66, 0.85, 0.203])
middle = fig.add_axes([0.086, 0.471, 0.85, 0.142])
for ax in [top, middle]:
    ax.set_xlim(-17.5, 9.5)
    ax.axvspan(-11.5, -0.5, color="#f2f4f6", zorder=-1)
    ax.axvline(0, color="#d2a391", ls="--", lw=1)
    ax.set_xticks(np.arange(-16, 9, 4))
    ax.yaxis.grid(color=GRID, linewidth=0.7)
    ax.tick_params(pad=6)
top.tick_params(labelbottom=False)
top.set_ylabel("Aperture loss (%)")
middle.set_ylabel("Centroid offset\n(K2 pixels)")
middle.set_xlabel("K2 cadences relative to the dip  ·  29.42 minutes per cadence", labelpad=9)
for ax, key, color, scale in [(top, "loss", K2, 100), (middle, "offset", BLUE, 1)]:
    for _, a in d.groupby("epic"):
        ax.plot(a.dt, a[key] * scale, color=color, alpha=0.27, lw=0.8, marker="o", ms=2)
    a = d.groupby("dt")[key].median()
    ax.plot(a.index, a * scale, color=color, lw=2.3, marker="o", ms=3.3, zorder=3)
    ax.scatter([0], [a[0] * scale], s=44, edgecolor="white", color=color, zorder=4)
top.set_ylim(-12, 96)
top.set_yticks([0, 25, 50, 75])
middle.set_ylim(-0.2, 4.2)
middle.set_yticks([0, 1, 2, 3, 4])
top.text(-6, 59, "11 missing K2 flux samples", ha="center", color=MUTED, size=10)
top.text(-6, 43, "No measurement of the onset", ha="center", color=MUTED, size=10)
top.text(1.3, 61, "21 of 22 trigger together", weight="bold", color=K2, size=11)
top.text(1.3, 82, f"{100 * c.loss.median():.1f}% median loss", color=K2)
if center:
    a = d.groupby("dt").depth.median()
    top.plot(a.index, a * 100, color=GREEN, lw=2.1, marker="D", ms=3.2, zorder=5)
    top.text(1.3, 36, f"TESS median  {100 * c.depth.median():+.2f}%  (n = {center})", color=GREEN)
else:
    top.text(1.3, 36, "TESS contrast shown below", color=GREEN)
middle.text(
    1.3, 3.37, f"{c.offset.median():.2f} pixels of median motion", weight="bold", color=BLUE
)
middle.text(1.3, 2.36, "Coarse pointing flag set", color=BLUE)
middle.text(
    -6,
    2.1,
    "Thin traces show individual stars\nBold traces show medians",
    ha="center",
    va="center",
    color=MUTED,
    linespacing=1.5,
)
fig.text(0.083, 0.365, "Two TESS frames test the timing", size=14, weight="bold")
fig.text(
    0.083,
    0.331,
    "A half-hour dip would cover about 26% of one frame and 72% of the next. TESS shows little change.",
    color=MUTED,
    size=10,
)
ratios = pd.read_csv(ROOT / "contrast.csv").query("aperture==1.8").sort_values("loss")
refs = pd.read_csv(ROOT / "reference_contrasts.csv")
left = fig.add_axes([0.086, 0.103, 0.48, 0.176])
right = fig.add_axes([0.664, 0.103, 0.272, 0.176])
left.yaxis.grid(color=GRID, linewidth=0.7)
x = np.arange(1, len(ratios) + 1)
left.vlines(x, 100 * ratios.measured, 100 * ratios.expected, color="#d1dae0", lw=1.6, zorder=1)
left.scatter(x, 100 * ratios.expected, c=K2, s=20, label="K2 prediction")
left.scatter(
    x, 100 * ratios.half, marker="o", facecolors="none", edgecolors=K2, s=22, label="Half depth"
)
left.scatter(x, 100 * ratios.measured, c=GREEN, marker="D", s=17, label="TESS")
left.set_xlim(0, 22)
left.set_xticks([1, 5, 9, 13, 17, 21])
left.set_ylim(-2.7, 40.5)
left.set_yticks([0, 10, 20, 30, 40])
left.set_xlabel("21 targets in order of K2 loss", labelpad=7)
left.set_ylabel("Frame contrast (%)")
left.legend(loc="upper left", fontsize=8.5, frameon=False, borderpad=0.2, handletextpad=0.4)
right.yaxis.grid(color=GRID, linewidth=0.7)
right.hist(
    100 * refs.measured,
    bins=np.arange(-0.14, 0.1501, 0.014),
    color="#99afbf",
    edgecolor="white",
    linewidth=0.6,
)
right.axvline(100 * ratios.measured.median(), lw=2.7, color=GREEN)
right.set_xlabel("Median frame contrast (%)", labelpad=7)
right.set_ylabel("Earlier pairs")
right.set_xlim(-0.15, 0.15)
right.set_xticks([-0.1, 0, 0.1])
right.text(0.55, 0.88, "TESS", weight="bold", size=9.6, color=GREEN, transform=right.transAxes)
right.text(
    0.55,
    0.78,
    f"{100 * ratios.measured.median():+.3f}%",
    weight="bold",
    size=9.6,
    color=GREEN,
    transform=right.transAxes,
)
left.set_title("Predicted and measured contrast", loc="left", size=10, weight="bold", pad=10)
right.set_title("165 earlier frame pairs", loc="left", size=10, weight="bold", pad=10)
fig.text(
    0.084,
    0.023,
    "Contrast is the first flux minus the second, divided by their sum. Each star’s typical contrast is removed.",
    color=MUTED,
    size=9,
)
fig.savefig(ROOT / "overlap.png", dpi=150)
plt.close(fig)
