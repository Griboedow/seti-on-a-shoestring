"""Draw conditional ray paths and projected one-radian baselines."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

from calculate import HERE, SCREENS, ray

ink, gray, grid = "#183049", "#506880", "#DDE6EE"
teal, amber, blue = "#00796E", "#BC5629", "#4966A8"
plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": gray,
                     "xtick.color": gray, "ytick.color": gray, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.titlecolor": ink})
fig, (a, b) = plt.subplots(1, 2, figsize=(12.7, 5.2))
fig.subplots_adjust(left=.077, right=.97, top=.71, bottom=.22, wspace=.28)
fig.text(.032, .902, "Where could two paths be separated?", size=19, weight="bold")
fig.text(.032, .827, "PSR B1937+21    /    327 MHz    /    2.9 kpc    /    One direct ray and one delayed by 528 μs, entirely by geometry",
         color=gray, size=11)
for ax in (a, b):
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both", which="both", length=0, pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=grid)
    ax.set_xlim(0, 1)

a.set_title("Transverse separation along the path", loc="left", pad=15)
a.set_xticks([0, .25, .5, .75, 1], ["Observer", "25%", "50%", "75%", "Pulsar"])
a.set_ylim(0, 20.8)
a.set_yticks(range(0, 21, 5))
a.set_ylabel("Separation (AU)")
for x, color, side in zip(SCREENS, (teal, blue, amber), ("left", "center", "right")):
    dist = ray(x, 528)["q_au"]
    a.plot([0, x, 1], [0, dist, 0], color=color, lw=2.2)
    a.scatter([x], [dist], color=color, s=48, zorder=5, edgecolors="white")
    a.annotate(f"{x:.1%} screen", (x, dist), xytext=(0, 10), textcoords="offset points",
               ha=side, weight="bold", color=color, fontsize=9.5)
a.set_xlabel("Position along the line of sight", labelpad=9)

b.set_title("Distance for one radian of relative phase", loc="left", pad=15)
b.set_xlabel("Screen position measured from the observer", labelpad=9)
b.set_yscale("log")
b.set_ylim(180, 36000)
b.set_yticks([250, 500, 1000, 2500, 5000, 10000, 25000])
b.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
b.set_ylabel("Projected displacement (km)")
b.set_xticks([.055, .25, .5, .75, .945], ["5.5%", "25%", "50%", "75%", "94.5%"])
for end, color in (("observer", teal), ("source", amber)):
    key = end + "_one_rad_km"
    grid_x = np.linspace(.01, .99, 500)
    b.plot(grid_x, [ray(x, 528)[key] for x in grid_x], color=color, lw=2.3)
    b.scatter(SCREENS, [ray(x, 528)[key] for x in SCREENS], color=color,
              s=48, zorder=5, edgecolors="white")
b.text(.23, 9900, "At the source", color=amber, weight="bold", ha="center")
b.text(.77, 9900, "At the observer", color=teal, weight="bold", ha="center")
b.text(.5, 1070, "2,453 km at midpoint", color=ink, ha="center", fontsize=9.5)
fig.text(.032, .033, "Each bend is a different screen hypothesis. The measured tail contains a blend of paths with unknown angular positions.",
         fontsize=10, color=gray)
fig.savefig(HERE / "geometry.png", dpi=155, facecolor="white")
plt.close(fig)
