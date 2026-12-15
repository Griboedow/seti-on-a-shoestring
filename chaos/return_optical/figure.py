"""Visualize the three selected stars and the effect of removing a periodic template."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from survey_paths import HERE

INK, TEAL, ORANGE, GRAY = "#192f47", "#00766d", "#bf542b", "#586e83"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": GRAY, "ytick.color": GRAY, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": "#c0cad1"})
df = pd.read_csv(HERE/"epochs.csv")
orb = pd.read_csv(HERE/"orbit.csv")
fig, axes = plt.subplots(1, 3, figsize=(11.5, 5), sharey=True)
fig.subplots_adjust(left=.085, right=.985, bottom=.22, top=.69, wspace=.14)
fig.text(.032, .907, "A shorter forecast horizon can come from ordinary cycles", size=18, weight="bold")
fig.text(.033, .837, "56 additional TESS visits. Each line connects the same observation before and after subtracting a periodic template.",
         size=10.6, color=GRAY)
for ax, (tic, d) in zip(axes, df.groupby("TICID"), strict=True):
    full = d[d.case.eq("full")].set_index("sector").sort_index()
    after = d[d.case.eq("period")].set_index("sector").sort_index()
    p = float(full.period_days.iloc[0])
    if tic == 269762258:
        after = orb[orb.model.eq("orbit") & orb.procedure.eq("subtract")].set_index("sector").loc[full.index]
        p = float(after.period.iloc[0])
    assert after.index.equals(full.index)
    ax.set_title(f"TIC {tic}", loc="left", fontsize=12, weight="bold", pad=23)
    ax.text(0, 1.035, f"{len(full)} visits   /   {p:.5f} days", transform=ax.transAxes, color=GRAY)
    xs = np.array([0., 1.])
    for j, (a, b) in enumerate(zip(full.pdc_q1, after.pdc_q1)):
        ax.plot(xs, [a, b], color="#8da7b7", alpha=.55, lw=.98)
    y = np.array([full.pdc_q1.median(), after.pdc_q1.median()])
    ax.plot(xs, y, color=INK, lw=2.2, zorder=4)
    ax.scatter(xs, y, color=[TEAL, ORANGE], s=40, zorder=5)
    for pos, val, colour in zip(xs, y, (TEAL, ORANGE)):
        ax.text(pos, val+.065, f"{val:.2f}", ha="center", color=colour, weight="bold",
                bbox=dict(fc="white", ec="none", pad=.6, alpha=.9), zorder=7)
    ax.set(xlim=(-.20, 1.20), xticks=xs, xticklabels=["Observed", "Residual"])
    ax.tick_params(length=0, pad=5)
    ax.axhline(.4, color=GRAY, lw=1, ls=(0, (3, 3)))
    ax.grid(axis="y", color="#e1e7eb", lw=.85)
    ax.set_axisbelow(True)
axes[0].set_ylabel("One-step prediction score", labelpad=6)
axes[0].set_ylim(min(-.55, df[df.case.eq("period")].pdc_q1.min()-.08), 1.16)
fig.text(.035, .086, "Dark lines connect medians. Dashed lines mark the 0.40 cutoff. Negative scores mean the predictor loses to a constant.",
         size=9.6, color=GRAY)
fig.text(.035, .035, "The middle panel uses the independently published orbital period, identified after the first subtraction left two crossings.",
         size=9.6, color=GRAY)
fig.savefig(HERE/"cycles.png", dpi=150)
