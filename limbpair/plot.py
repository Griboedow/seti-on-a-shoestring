"""Visit-by-visit fitted opacity difference and conditional recovery."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from fit import HERE, VISITS, SEP

data = pd.read_csv(HERE/"controls.csv", dtype={"visit": str})
sim = pd.read_csv(HERE/"recovery.csv")
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.5))
colors = ["#08635c", "#41998a", "#b45120", "#803656"]
a.axhline(0., c="#8a94a5", lw=1)
for i, v in enumerate(VISITS):
    table = data[(data.method == "primary") & (data.visit == v)]
    a.errorbar(table.spacing+.065*(i-1.5), 100*table.estimated, yerr=100*table.sigma,
               color=colors[i], capsize=3, fmt="o", label=["28 June","28 Oct","22 June","23 July"][i])
a.set_xticks(SEP)
a.set_xlabel("Offset (planet radii)")
a.set_ylabel("Leading minus trailing opacity (%)")
a.set_title("Four JWST transits of TRAPPIST-1 e", loc="left")
a.legend(ncol=2, frameon=False, loc="lower right", fontsize=9)
a.set_ylim(-13, 8)
rates = sim.groupby("pattern").sum().loc[["0.02", "0.05", "0.1", "0.2"]]
x = np.arange(4)
b.bar(x-.17, 100*rates.passed/rates.trials, .34, label="Passed", color=colors[0])
b.bar(x+.17, 100*rates.exact/rates.trials, .34, label="Also got spacing right", color=colors[2])
b.set_xticks(x, ["2", "5", "10", "20"])
b.set_ylim(0, 115)
b.set_xlabel("One-sided opacity added (%)")
b.set_ylabel("Recovery (%)")
b.legend(frameon=False, ncol=2, fontsize=9)
b.set_title("8,192 simulations per level", loc="left")
for ax in [a, b]:
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=.15)
fig.tight_layout()
fig.savefig(HERE/"visits.png", dpi=155)
