"""Visualize every phase match and the comparison field."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
navy, teal, amber = "#163750", "#00776e", "#b44921"


def run():
    data = pd.read_csv(ROOT / "matched_scans.csv").query("part == 'all'")
    sides = pd.read_csv(ROOT / "matched_sides.csv").query("part == 'all' and width == .125")
    pairs = pd.read_csv(ROOT / "matched_controls.csv").dropna()
    plt.rcParams.update({"text.color": navy, "xtick.color": navy, "ytick.color": navy,
                         "axes.labelcolor": navy, "axes.edgecolor": "#bad0dc", "font.size": 10})
    fig = plt.figure(figsize=(11.6, 6.05))
    g = fig.add_gridspec(2, 2, left=.091, right=.965, top=.758, bottom=.185,
                         width_ratios=(1.61, 1), wspace=.26, hspace=.45)
    fig.text(.042, .912, "LHS 1817 lost the most light near its old maximum", size=18, weight="bold")
    fig.text(.043, .845, "Each dot at left compares a 2010 scan with the median of 11–17 later visits at the same orbital phase.", size=11)
    assert (data["count"].min(), data["count"].max()) == (11, 17)
    for k, label in enumerate(["March 2010", "September 2010"]):
        a = fig.add_subplot(g[k, 0])
        d = data[data.early == k]
        row = sides[sides.early == k].iloc[0]
        phase = (d.phase + .25) % 1 - .25
        colour = np.where(abs(phase) <= .125, teal, np.where(abs(phase - .5) <= .125, amber, "#7391a6"))
        a.axhline(0, color=navy, lw=.9, zorder=-1)
        for centre, mean, c in [(0, row.bright, teal), (.5, row.faint, amber)]:
            a.axvspan(centre-.125, centre+.125, facecolor=c, alpha=.075, edgecolor="none")
            a.hlines(mean, centre-.125, centre+.125, color=c, lw=2)
            a.text(centre, 20.25, f"{mean:+.2f} mJy", color=c, size=9, weight="bold", ha="center")
        a.scatter(phase, d.loss, c=colour, s=40, edgecolor="white", lw=.9, zorder=3)
        a.set(xlim=(-.25, .75), ylim=(-5, 24), yticks=[0, 10, 20], ylabel="Loss (mJy)")
        a.set_xticks([-.25, 0, .25, .5, .75], ["−0.25", "0", "0.25", "0.50", "0.75"])
        a.set_title(label, loc="left", size=11, weight="bold", color=navy)
        if k:
            a.set_xlabel("Orbital phase   ·   One cycle takes 7.44 hours")
        a.spines[["top", "right"]].set_visible(False)
    b = fig.add_subplot(g[:, 1])
    other = pairs.query("star != 0")
    x, y = 100 * pairs.query("star == 0")[["march", "september"]].iloc[0]
    b.axhline(0, color="#a9bfce", lw=.85)
    b.axvline(0, color="#a9bfce", lw=.85)
    b.scatter(100 * other.march, 100 * other.september, color="#427391", s=15, alpha=.55, lw=0)
    b.scatter(x, y, color=teal, s=90, edgecolor="white", lw=1.2)
    b.text(x-.67, y-.1, f"LHS 1817\n{x:.2f}%, {y:.2f}%", ha="right", va="center", color=teal, weight="bold")
    b.set(xlim=(-7.5, 10.2), ylim=(-7.5, 10.2), xticks=[-5, 0, 5, 10], yticks=[-5, 0, 5, 10],
          xlabel="March contrast (%)", ylabel="September contrast (%)")
    b.set_title(f"Same test on {len(other)} comparison stars", loc="left", color=navy, weight="bold", size=11)
    b.spines[["top", "right"]].set_visible(False)
    fig.text(.043, .043, "Contrast is the difference between the two shaded windows as a fraction of early mean light. Both rows share later data.", size=9.6)
    fig.savefig(ROOT / "matched.png", dpi=150)


if __name__ == "__main__":
    run()
