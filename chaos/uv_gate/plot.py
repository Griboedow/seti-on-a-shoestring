"""Render the frozen timing comparison and the later instrument audit."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.environ["MPLCONFIGDIR"] = str(HERE/"scratch"/"mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

a = pd.read_csv(HERE/"curve.csv")
d = pd.read_csv(HERE/"exposures.csv").pivot(index="exposure", columns="tick_s", values="energy")
flags = pd.read_csv(HERE/"headers.csv").set_index("exposure").loc[d.index, "MOD8FLAG"]
ink, grey, teal, red, fog = "#15354b", "#586e81", "#007667", "#ac4916", "#dce7ea"
fig, (x, y) = plt.subplots(1, 2, figsize=(11.4, 4.65))
fig.subplots_adjust(left=.072, right=.97, top=.715, bottom=.205, wspace=.23)
fig.text(.032, .924, "MV Lyrae    /    A longer tick helps, but the best duration changes",
         fontsize=16, weight="bold", color=ink)
fig.text(.033, .855, "Simulated equal-open-time words on XMM-Newton ultraviolet measurements. Each test group contains four exposures.",
         fontsize=10.4, color=grey)
for ax in [x, y]:
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=fog, lw=.9)
    ax.tick_params(length=0, colors=ink, labelsize=9.5, pad=4)
x.set_title("Bit accuracy by tick duration", color=ink, loc="left", fontsize=11.2, weight="bold", pad=16)
x.axvspan(76.8, 83.2, color="#e0e9f1")
for part, label, c, marker in [("A", "A", grey, "s"), ("B", "B", teal, "o"), ("C", "C", red, "D")]:
    p = a[a.group == part]
    x.plot(p.tick_s, p.energy, marker=marker, markersize=4.8, color=c, lw=1.2 if part == "A" else 2,
           ls="--" if part == "A" else "-", label=label)
    x.text(124, p.energy.iloc[-1], label, color=c, va="center", weight="bold", fontsize=10)
x.set_xlim(6, 133)
x.set_ylim(.47, .87)
x.set_yticks([.5, .6, .7, .8])
x.yaxis.set_major_formatter(PercentFormatter(1))
x.set_xticks([10, 20, 30, 40, 60, 80, 120])
x.axhline(.5, c=grey, lw=.8, ls=":")
x.text(32, .518, "Chance", ha="center", color=grey, fontsize=9)
x.text(80, .563, "Selected", ha="center", color=ink, fontsize=9)
x.set_xlabel("Seconds per tick", color=ink, labelpad=6)
y.set_title("80 s minus 120 s, percentage points", color=ink, loc="left", fontsize=11.2, weight="bold", pad=16)
delta = 100*(d[80]-d[120])
ex = np.arange(6, 19)
y.bar(ex, delta, color=[grey if warning else teal for warning in flags], width=.68)
for boundary in [10.5, 14.5]:
    y.axvline(boundary, c=grey, ls=":", lw=.9)
for at, value in [(8, "A"), (12.5, "B"), (16.5, "C")]:
    y.text(at, 24.7, value, color=ink, va="center", ha="center", fontsize=10.3, weight="bold")
y.set_ylim(-20, 27)
y.set_yticks([-20, -10, 0, 10, 20])
y.set_xticks(ex)
y.set_xlim(5.3, 18.7)
y.axhline(0, c=ink, lw=.9)
y.set_xlabel("Exposure number", color=ink, labelpad=6)
fig.text(.037, .041, "A selected 80 s. B and C test it on later data. Gray bars mark detector warnings in exposures 6–13. Each bit takes 12 ticks.",
         fontsize=9.7, color=grey)
fig.savefig(HERE/"duration.png", dpi=150)

