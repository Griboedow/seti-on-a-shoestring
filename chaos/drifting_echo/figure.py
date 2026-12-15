"""Measured moving peaks, and a controlled view of the differential-phase correction."""
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent
navy, teal, ochre, ink = "#255c92", "#07877e", "#c45e30", "#1a3549"
plt.rcParams.update({"font.family":"DejaVu Sans", "axes.spines.right":False, "axes.spines.top":False,
                     "axes.edgecolor":"#b3c2ca", "axes.labelcolor":"#264357", "text.color":ink,
                     "xtick.color":"#42586d", "ytick.color":"#42586d", "font.size":10.2})
fig, axes = plt.subplots(1, 3, figsize=(14.5, 5))
fig.subplots_adjust(left=.06, bottom=.22, top=.73, right=.985, wspace=.34)
fig.text(.032,.907,"A moving reference can preserve the sign of a delayed field", weight="bold", size=18)
fig.text(.032,.837,"W3(OH), February 2016   /   Measured lag products on the left, separate simulated links in the other panels", color="#435e72", size=11)
obs = [pd.read_csv(HERE/(s+"_scores.csv")) for s in "ABC"]
z = pd.read_csv(HERE/"sensitivity.csv")
ax = axes[0]
for j, color in enumerate([navy, teal, ochre]):
    vals = [r.score.iloc[j] for r in obs]
    ax.plot(range(3), vals, "o-", color=color, ms=5, label=str(obs[0].line.iloc[j])+" MHz")
ax.set(xticks=[0,1,2], xticklabels=["A fit","B","C"], ylim=(0,.18),
       xlabel="Separate intervals in one observation", ylabel="Rotating-axis score")
ax.axhline(.16, color=ink, ls="--", lw=1.1)
ax.legend(frameon=False, loc="upper right", ncol=1, fontsize=8.5, bbox_to_anchor=(1,.91))
ax=axes[1]
for name, label, style, color in [("chaos","Chaotic","o-",navy),("iid","Random","s--",ochre)]:
    group = z[z.case == name]
    ax.plot(group.amplitude*100, group.recovered/96, style, color=color, ms=5.5, label=label)
ax.set(xticks=[10,20,40,80], ylim=(-.035,1.08), xlabel="Copy field relative to direct field (%)",
       ylabel="Correct delay, rate and duration")
ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
ax.legend(loc="lower right",frameon=False,fontsize=9)
ax=axes[2]
g = z[(z.case == "chaos") & (z.amplitude >= .2)]
for j, (label, values, color) in enumerate([("Fixed axis", g.fixed_errors/g.known_bits, ochre),
                                             ("Tracking", g.tracked_errors/g.known_bits, teal)]):
    ax.bar(np.arange(3)+.175*(2*j-1), values, width=.33, label=label, color=color)
ax.set(xticks=[0,1,2], xticklabels=["20%","40%","80%"], ylim=(0,.61),
       xlabel="Chaotic copy field amplitude", ylabel="Sign error at known symbol times")
ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=9, columnspacing=1.2)
for a, title in zip(axes, ["No line reaches the threshold", "Both reference types work", "Motion matters for reading signs"]):
    a.set_title(title, fontsize=11, loc="left", weight="bold", pad=12)
    a.grid(axis="y", alpha=.18)
    a.set_axisbelow(True)
fig.text(.032,.032,"Simulations use the 2017 spectra.   Center, 96 trials per amplitude and generator.   Right, the same accepted trials with and without tracking, conditional on correct acquisition.", size=9, color="#496375")
fig.savefig(HERE/"motion.png", dpi=150)
