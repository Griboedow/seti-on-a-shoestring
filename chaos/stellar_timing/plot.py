"""Show the benefit and the cost of using a clock with large natural excursions."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE = "#2667A3"
TEAL = "#10786E"
RUST = "#B24729"
INK = "#162F44"
PALE = "#DAE3E8"
FAINT = "#4E6478"
STARS = [(6186029, "V445 Lyr", RUST), (6070714, "V784 Cyg", BLUE), (9947026, "V2470 Cyg", TEAL)]


def plot():
    cost = pd.read_csv(HERE/"cost.csv")
    cost = cost[(cost["mode"] == "binary") & (cost.spacing_s == 192)].set_index("kic")
    sims = pd.read_csv(HERE/"sensitivity.csv")
    sims = sims[sims["mode"] == "binary"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": FAINT, "ytick.color": FAINT, "font.size": 10})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.9), gridspec_kw={"width_ratios": [1, 1.15]})
    fig.subplots_adjust(left=.115, bottom=.23, right=.97, top=.73, wspace=.29)
    fig.text(.028, .925, "An irregular clock masks small timing adjustments in V445 Lyr",
             fontsize=16, weight="bold")
    fig.text(.028, .855, "Kepler short cadence   /   Simulated binary adjustments to measured RR Lyrae pulse times",
             color=FAINT, fontsize=11)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=5)
        ax.set_axisbelow(True)
    a.set_title("Central 90% width of interval residuals", loc="left", fontsize=11, weight="bold", pad=12)
    a.grid(axis="x", color=PALE, linewidth=.75)
    for i, (kic, label, c) in enumerate(STARS):
        row = cost.loc[kic]
        low, high = row.natural_width_s, row.shifted_width_s
        a.plot([low, high], [2-i, 2-i], color=c, lw=2.7)
        a.scatter(low, 2-i, edgecolor=c, facecolor="white", s=72, lw=2, zorder=4)
        a.scatter(high, 2-i, color=c, s=60, zorder=5)
        a.text(np.sqrt(low*high), 2-i+.20, f"{low:,.0f} → {high:,.0f} s", ha="center",
               color=c, fontsize=10, weight="bold")
    a.set_xscale("log")
    a.set_xlim(25, 2750)
    a.set_ylim(-.45, 2.56)
    a.set_yticks([2, 1, 0], [s[1] for s in STARS])
    a.set_xticks([30, 100, 300, 1000, 2000], ["30", "100", "300", "1,000", "2,000"])
    a.minorticks_off()
    a.set_xlabel("Seconds, before and after a 192 s grid", labelpad=9)
    b.set_title("Trials passing the checks in all three blocks", loc="left", fontsize=11, weight="bold", pad=12)
    b.grid(axis="y", color=PALE, linewidth=.75)
    for i, (kic, label, c) in enumerate(STARS):
        s = sims[sims.kic == kic].sort_values("spacing_s")
        x = np.arange(len(s))+(i-1)*.24
        b.bar(x, s.passed, width=.213, color=c, label=label)
        for t, n in zip(x, s.passed):
            b.text(t, n+.7, str(n), ha="center", color=c, fontsize=8.5, weight="bold")
    b.set(ylim=(0, 40), yticks=[0, 8, 16, 24, 32])
    b.set_xticks(np.arange(len(s)), [str(int(z)) for z in s.spacing_s])
    b.set_xlabel("Planted spacing in seconds", labelpad=9)
    b.legend(loc="upper left", ncol=3, fontsize=9, frameon=False, handlelength=1, columnspacing=1.3,
             borderpad=.1, bbox_to_anchor=(-.01, 1.01))
    fig.text(.028, .042, "32 trials per setting, before the surrogate test. A grid with no message also passes for V445 Lyr at 192 s.",
             fontsize=10, color=FAINT)
    fig.savefig(HERE/"timing.png", dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    plot()
