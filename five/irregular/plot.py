"""Summarize the observed depth partition and confirmed transit comparisons."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
r = pd.read_csv(HERE / "rows.csv").query('name == "HD 139139"')
a = pd.read_csv(HERE / "summary.csv").iloc[0]
controls = pd.read_csv(HERE / "extra_controls.csv").query("eligible")
ink, grey, pale, blue, red = "#173044", "#536C7A", "#DFE7EA", "#38748B", "#BF552D"
plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink,
                     "xtick.color": grey, "ytick.color": grey,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": pale})
fig, (ax, comp) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios":[1.25, 1]})
fig.subplots_adjust(left=.06, right=.97, top=.79, bottom=.22, wspace=.37)
fig.text(.06, .923, "HD 139139    /    The dimming largely bypassed the three brightest rows",
         weight="bold", fontsize=18)
ax.set_title("Share of the total dip by row of column 550", fontsize=13, loc="left", pad=10)
ax.axvspan(228.5, 231.5, color="#F1F4F4", zorder=-1)
d = 100*r.depth_in_total_units/a.A
ax.bar(r.row-.17, 100*r["median"]/r["median"].sum(), width=.34,
       color="#94B9C9", label="Uniform gain model¹")
ax.bar(r.row+.17, d, width=.34, color=red, label="Measured")
ax.text(230, 29, "Core\n1.6% total", fontsize=10, ha="center", color=grey)
for i in [3, 9]:
    ax.text(r.row[i]+.17, d[i]+1.2, f"{d[i]:.1f}%", ha="center", color=red, fontsize=10)
ax.set(xlabel="Detector row", xticks=r.row, ylim=(-1, 56), xlim=(224.4,236.6))
ax.set_yticks(range(0,51,10), [f"{i}%" for i in range(0,51,10)])
ax.set_axisbelow(True)
ax.grid(axis="y", color=pale)
ax.tick_params(length=0, pad=6)
ax.legend(loc="upper right", frameon=False, fontsize=10, ncol=1)
comp.set_title("Fraction of predicted core loss seen", fontsize=13, loc="left", pad=10)
names = ["HD 139139", *sorted(controls.name.unique())]
comp.axvline(0, color=pale, lw=1.2)
comp.axvline(100, color=grey, lw=1.2, ls="--")
comp.text(97, 5.9, "Uniform gain", ha="right", color=grey, fontsize=10)
for j, name in enumerate(names):
    z = [a.B_over_A] if j == 0 else controls[controls.name==name].B_over_A.to_numpy()
    y = 6 - j + .17*(np.arange(len(z))-(len(z)-1)/2)
    comp.scatter(np.array(z)*100, y, marker="D" if j == 0 else "o", color=red if j == 0 else blue,
                 s=53 if j == 0 else 31, zorder=3)
    if j == 0:
        comp.text(9, 6, f"{100*z[0]:.1f}%", va="center", color=red)
comp.set(ylim=(-.6,6.6), xlim=(-8,103), xlabel="Measured core loss / predicted core loss")
comp.set_xticks(range(0,101,20), [f"{i}%" for i in range(0,101,20)])
comp.set_yticks(range(6,-1,-1),names)
comp.tick_params(length=0, pad=6)
comp.set_axisbelow(True)
comp.grid(axis="y", color=pale)
fig.text(.06,.046,"¹ Approximation using the median row profile. The measured column carries 84% of the total dip. Each blue point is one eligible planet campaign.",color=grey,fontsize=10)
fig.savefig(HERE / "column.png",dpi=140)
