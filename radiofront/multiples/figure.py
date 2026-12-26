"""Show all same-date peak pairs against gas and frequency-multiplier predictions."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from search import BANDS, HERE, array, predict

dark = "#1e3549"
blue = "#086880"
copper = "#ac471e"
gray = "#a8b7c1"
plt.rcParams.update(
    {
        "text.color": dark,
        "axes.labelcolor": dark,
        "xtick.color": dark,
        "ytick.color": dark,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": gray,
        "font.size": 10,
    }
)
fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.25))
fig.subplots_adjust(left=0.085, right=0.97, bottom=0.22, top=0.75, wspace=0.22)
fig.text(
    0.04,
    0.90,
    "No exact harmonic triple among the listed WX Ser peaks",
    weight="bold",
    size=16.2,
)
fig.text(
    0.04,
    0.83,
    "The 129 GHz peaks miss the tripled frequencies by at least 0.88 km/s.",
    size=11.2,
)
g = pd.read_csv(HERE / "lines.csv").dropna(subset=list(BANDS))
base = array(g.SiO43)
for j, (ax, band) in enumerate(zip(axes, BANDS[1:], strict=True)):
    x, y = np.broadcast_arrays(base[:, :, None], array(g[band])[:, None, :])
    xv = np.linspace(-2, 14, 100)
    z = predict(xv)[:, j]
    ax.fill_between(xv, z - 0.4, z + 0.4, color="#f2d5c9")
    ax.plot(xv, z, color=copper, lw=1.1)
    ax.plot(xv, xv, color=blue, lw=1.0, ls="--")
    ax.scatter(x.ravel(), y.ravel(), s=20, alpha=0.55, color=dark, lw=0)
    ax.set(
        xlim=(-2, 14),
        ylim=(-2, 14),
        xticks=np.arange(0, 14, 2),
        yticks=np.arange(0, 14, 2),
        xlabel="43 GHz peak velocity (km/s)",
        ylabel=band[3:] + " GHz peak velocity (km/s)",
    )
    ax.set_title(
        ["Double frequency on 13 of 32 dates", "Triple frequency on 0 of 32 dates"][j],
        loc="left",
        size=11.5,
        weight="bold",
    )
fig.text(0.043, 0.079, "Same-date peak pairs", color=dark, weight="bold", size=9.6)
fig.text(
    0.31, 0.079, "Dashed line = same gas velocity", color=blue, weight="bold", size=9.6
)
fig.text(
    0.65,
    0.079,
    "Shaded band = harmonic ±0.4 km/s",
    color=copper,
    weight="bold",
    size=9.6,
)
fig.savefig(HERE / "multiples.png", dpi=145)
