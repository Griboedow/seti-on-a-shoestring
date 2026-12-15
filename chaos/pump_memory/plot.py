"""Draw the validation summary from saved scores."""
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
os.environ["MPLCONFIGDIR"] = str(ROOT/"scratch"/"mpl")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

a = pd.read_csv(ROOT/"validation_scores.csv")
rows = a.groupby("khz").mean()
navy, teal, bronze, ash, band = "#122e46", "#007667", "#a94c0d", "#617388", "#e7f4ef"
fig, (left, right) = plt.subplots(1, 2, figsize=(11.2, 4.65), width_ratios=(1.12, 1))
fig.subplots_adjust(left=.085, right=.935, top=.75, bottom=.185, wspace=.66)
fig.text(.039, .923, "Can the light identify the earlier pump setting?", color=navy,
         fontsize=17, weight="bold")
fig.text(.04, .85, "Across nine held-out frequency pairs, only 43 kHz cleared both timing controls by ten points in both test columns.",
         fontsize=10.4, color=ash)
for ax in (left, right):
    ax.spines[:].set_visible(False)
    ax.set_xlim(.45, 1.02)
    ax.set_xticks(np.arange(.5, 1.01, .1))
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.tick_params(length=0, labelcolor=navy, labelsize=9.5)
    ax.grid(axis="x", color="#dde6e8", zorder=-1)
    ax.set_axisbelow(True)

y = np.arange(len(rows))
left.axhspan(1.58, 2.42, color=band, zorder=-2)
left.set_yticks(y, [f"{i} kHz" for i in rows.index])
left.set_ylim(8.7, -.7)
for key, off, color, marker, label in [
        ("pre", -.17, bronze, "^", "Before"), ("early", 0, teal, "o", "After"),
        ("late", .17, ash, "s", "Later")]:
    left.scatter(rows[key], y+off, c=color, s=40 if key == "early" else 23,
                 marker=marker, label=label, linewidth=0, zorder=3)
left.legend(ncol=3, loc="upper left", bbox_to_anchor=(-.08, 1.139), frameon=False,
            columnspacing=1.5, handletextpad=.1, fontsize=9.6, labelcolor=navy)
right.set_title("43 kHz   ·   23–116 µs after offset", color=navy,
                fontsize=11, loc="left", weight="bold", pad=10)
labels = ["Scaled linear", "After", "Linear", "Raw reference", "Before", "Later", "Digital monitor"]
keys = ["scaled", "early", "linear", "raw_reference", "pre", "late", "monitor"]
right.set_yticks(np.arange(len(keys)), labels)
right.set_ylim(6.7, -.7)
for i, (key, color) in enumerate(zip(keys, [navy, teal, navy, ash, bronze, ash, ash])):
    score = rows.loc[43, key]
    right.hlines(i, .5, score, color=color, lw=5, zorder=2)
    right.text(score+.012, i, f"{100*score:.1f}%", ha="left", va="center",
               color=color, fontsize=9.8, weight="bold", clip_on=False)
fig.text(.043, .048, "Balanced accuracy averaged over two test columns. Each input setting labels a whole run. Chance is 50%.",
         fontsize=9.6, color=ash)
fig.savefig(ROOT/"timing.png", dpi=150, facecolor="white")

