"""Display the preset duration sweep and the separately forecast cost of calibration."""
from pathlib import Path
import csv
import os

import numpy as np
from archive import HERE

os.environ.setdefault("MPLCONFIGDIR", str(HERE/"scratch"/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def data(name):
    with (HERE/name).open() as fp:
        return list(csv.DictReader(fp))


def build():
    plt.rcParams.update({"font.size":10.2, "text.color":"#182e44", "axes.labelcolor":"#243c53",
                         "axes.edgecolor":"#afbec9", "axes.spines.top":False, "axes.spines.right":False,
                         "xtick.color":"#334e64", "ytick.color":"#334e64"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    rows = data("late_trials.csv")
    palette = ("#005fa3", "#ba5217", "#20816e")
    for mode, name, color, point in zip(("negative", "passive", "four_reads"),
                                         ("Negative doubler", "Passive", "Four-read reversal"),
                                         palette, ("o", "s", "^")):
        subset = [r for r in rows if r["mode"] == "fixed" and r["reader"] == mode and r["divisor"] == "32"]
        a.plot([int(r["slot_ms"]) for r in subset], [100*float(r["joint_accuracy"]) for r in subset],
               marker=point, label=name, lw=2, color=color)
    a.set_xscale("log")
    ticks = [5, 10, 25, 50, 125, 250]
    a.set_xticks(ticks, [str(k) for k in ticks])
    a.minorticks_off()
    a.set(ylim=(25, 101), xlim=(4, 310), yticks=[30, 50, 70, 90, 100],
          xlabel="Slot duration (ms)", ylabel="Correct at both stations (%)")
    a.axhline(90, linewidth=1, color="#637480", linestyle="--")
    a.set_title("Late test · 5.625° input", fontweight="bold", loc="left")
    a.legend(frameon=False, loc="lower right", fontsize=9)
    rows = data("retune.csv")
    for j, (mode, name, c) in enumerate(zip(("fixed", "once", "refresh"),
                                  ("Original", "Update once", "Every 16 s"), palette)):
        subset = [r for r in rows if r["mode"] == mode and r["reader"] == "negative" and r["divisor"] == "64"]
        value = [50*int(r["joint"])/int(r["scheduled"]) for r in subset]
        bars = b.bar(np.arange(2)+.255*(j-1), value, width=.237, color=c, label=name)
        b.bar_label(bars, fmt="%.1f", fontsize=9, padding=3)
    b.set(ylim=(0, 115), yticks=[0, 25, 50, 75, 100], xlabel="Slot duration (ms)",
          ylabel="Correct / scheduled packets (%)")
    b.set_xticks([0, 1], ["10", "250"])
    b.legend(frameon=False, ncol=3, loc="upper center", fontsize=9, columnspacing=.9, handlelength=1.4)
    b.set_title("New exposure · 2.8125° input", fontweight="bold", loc="left")
    for ax in (a, b):
        ax.grid(axis="y", color="#dce4ec", linewidth=.7)
        ax.set_axisbelow(True)
    fig.savefig(HERE/"station_gap.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    build()
