"""Plot the folded profiles and all 16 target phase sectors using the saved tables."""

import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
result = json.loads((HERE / "diagnostic.json").read_text())
profile = np.loadtxt(HERE / "profile.csv", delimiter=",", skiprows=1)
measured = np.loadtxt(HERE / "map.csv", delimiter=",", skiprows=1)[:, 1:].T
period_ms = result["comb"]["period_s"] * 1000
peak = (profile[:, 1].argmax() + 0.5) / 256
t = ((profile[:, 0] + 0.5) / 256 - peak) * period_ms
plt.rcParams.update(
    {
        "font.size": 11,
        "axes.edgecolor": "#9dabad",
        "text.color": "#173044",
        "axes.labelcolor": "#173044",
        "xtick.color": "#344f61",
        "ytick.color": "#344f61",
    }
)
fig = plt.figure(figsize=(10.7, 7.2), facecolor="white")
fig.text(
    0.1,
    0.94,
    "A second pulse runs through the entire observation",
    fontsize=19,
    weight="bold",
)
fig.text(
    0.1,
    0.894,
    "MeerKAT   /   J1643−4505 field, 20 May 2019   /   Folded at 455.069 ms",
    fontsize=11,
    color="#466475",
)
a = fig.add_axes([0.1, 0.535, 0.775, 0.291])
b = fig.add_axes([0.1, 0.116, 0.775, 0.314])
for col, label, color, ls in (
    (1, "Off-pulse data in May", "#007b80", "-"),
    (2, "J1644−4559 in November", "#d46222", "--"),
):
    y = profile[:, col]
    a.plot(
        t,
        (y - np.median(y)) / (y.max() - np.median(y)),
        color=color,
        ls=ls,
        lw=2.3,
        label=label,
    )
a.set_xlim(-58, 73)
a.set_ylim(-0.12, 1.1)
a.spines[["top", "right"]].set_visible(False)
a.tick_params(labelbottom=False)
a.set_ylabel("Relative intensity", labelpad=9)
a.grid(axis="y", color="#e8eef0", zorder=-5)
a.legend(loc="upper left", frameon=False, fontsize=10)
a.text(
    0.982,
    0.9,
    f"Profile correlation  {result['profile']['correlation']:.3f}",
    ha="right",
    va="top",
    transform=a.transAxes,
    weight="bold",
)
b.set_title(
    "Second half of May recording   /   16 equal sectors of the target rotation",
    loc="left",
    pad=12,
    weight="bold",
    fontsize=11,
)
im = b.imshow(
    measured,
    origin="lower",
    extent=(-peak * period_ms, (1 - peak) * period_ms, 0, 1),
    aspect="auto",
    cmap="viridis",
    vmin=-0.3,
    vmax=1.5,
    interpolation="nearest",
)
b.set_xlim(*a.get_xlim())
b.set_yticks([0, 0.25, 0.5, 0.75, 1])
b.set_xlabel("Time from the extra pulse peak (ms)", labelpad=8)
b.set_ylabel("J1643−4505 phase", labelpad=7)
for y in (438 / 1024, 577 / 1024):
    b.plot([-58, -52], [y, y], color="white", lw=1.2)
b.text(
    -50,
    0.497,
    "Main pulse",
    va="center",
    ha="left",
    fontsize=9,
    color="white",
    weight="bold",
)
cb = fig.colorbar(im, cax=fig.add_axes([0.895, 0.116, 0.017, 0.314]))
cb.set_label("Mean intensity / off-bin SD", fontsize=10, labelpad=9)
fig.savefig(HERE / "neighbor.png", dpi=160)
