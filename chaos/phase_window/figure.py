"""Plot measured angular residuals combined with the explicit actuator assumptions."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from replay import HERE

INK, TEAL, ORANGE, GRAY = "#162e46", "#007267", "#b45124", "#577087"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": GRAY, "ytick.color": GRAY, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": "#c0cad1"})
d = pd.read_csv(HERE/"decisions.csv")
v = d[d.source.eq("VOYAGER1")]
g = v[v.arm.eq("doubling")]
fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.9), gridspec_kw={"width_ratios": [1.4, 1]})
fig.subplots_adjust(left=.075, right=.97, top=.73, bottom=.22, wspace=.28)
fig.text(.032, .9, "When can a small phase command carry a bit?", size=19, weight="bold")
fig.text(.033, .835, "Simulation using measured phase residuals from a Voyager 1 pointing.  One model update spans 22.02 ms.",
         size=11, color=GRAY)
for ax in (a, b):
    ax.set_xticks([1, 4, 6, 8, 10, 12, 14, 16])
    ax.set_xlim(.7, 16.3)
    ax.tick_params(length=0, pad=5)
    ax.set_xlabel("Updates before readout", labelpad=8)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e1e7eb")
    ax.axvspan(7.5, 9.5, color=TEAL, alpha=.075)
a.set_ylim(-3, 106)
a.set_ylabel("Robust decisions (%)", labelpad=7)
for arm, label, colour, marker in [("doubling", "Doubling or equal linear gain", TEAL, "o"),
                                    ("weak", "Same small kick, no gain", GRAY, "s")]:
    s = v[v.arm.eq(arm)]
    a.plot(s.h, 100*s.fraction, color=colour, marker=marker, lw=2.3, markersize=4.5, label=label)
a.legend(loc="lower left", frameon=False, fontsize=9.5, handlelength=2.5)
a.annotate("240 / 240", (8, 100), xytext=(3.6, 96), fontsize=10, color=TEAL, weight="bold",
           arrowprops=dict(arrowstyle="-", color=TEAL))
a.text(12.1, 9, "No guarantee", color=TEAL, size=9)
b.set_ylim(-5, 155)
b.set_ylabel("Phase (degrees)", labelpad=7)
b.set_yticks([0, 30, 60, 90, 120, 150])
b.plot(g.h, g.offset_deg, color=TEAL, marker="o", markersize=4.5, lw=2.2)
b.plot(g.h, g.error_deg, color=ORANGE, marker="o", markersize=4.5, lw=2.2)
b.text(4.5, 130, "Uncertainty radius", color=ORANGE, weight="bold")
b.text(15.95, 78, "Signal offset", color=TEAL, weight="bold", ha="right")
b.annotate("", (11.98, 134), (11.1, 133), arrowprops=dict(arrowstyle="->", color=ORANGE))
fig.text(.034, .047, "Robust means correct for every allowed disturbance.  Both bit signs use the same pairs.  No spacecraft data were decoded.",
         color=GRAY, size=9.5)
fig.savefig(HERE/"window.png", dpi=150)
