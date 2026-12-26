"""Show which age and error assumptions control the two elemental tests."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from contrast import CUT


d = pd.read_csv("stress.csv")
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
colors = {"Ca": "#006f74", "Ti": "#ac4715"}
for j, label in enumerate(["margin", "floor"]):
    ax = axes[j]
    ax.axhspan(0, CUT, facecolor="#edf0f4")
    ax.axhline(CUT, color="#565e73", lw=1, ls=":")
    for e in ["Ca", "Ti"]:
        for name, style in [("legacy", "-"), ("xu2013", "--")]:
            frame = d[(d.model == name) & (d.element == e) & (d.horizon <= 4.)]
            ax.plot(frame.horizon, frame[label], lw=2, color=colors[e], ls=style,
                    label=e+("   Grid" if style == "-" else "   Xu et al."))
    ax.set_ylim(0, 4.1)
    ax.set_xlim(0, 4.)
    ax.set_title(["Published errors", "Minimum error of 0.1 dex"][j], loc="left")
    ax.set_xlabel("Oldest permitted delivery (Mg settling times)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(.12, .23, "Below the screening threshold", color="#505970", fontsize=9)
axes[0].set_ylabel("Excess over mixture bound (standard errors)")
fig.suptitle("PG 1225−079   /   Two groups of refractory elements", x=.077, ha="left", fontsize=14)
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False)
fig.tight_layout(rect=(0, .09, 1, .99))
fig.savefig("stress.png", dpi=160)
