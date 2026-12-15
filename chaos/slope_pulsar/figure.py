"""Plot the frozen power acquisition and exact simulated transfers."""
import os
from pathlib import Path
import csv
import json
import numpy as np

HERE = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(HERE/"scratch"/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def build():
    plt.rcParams.update({"font.size":10.5, "axes.spines.top":False, "axes.spines.right":False,
                         "axes.edgecolor":"#b3c1cf", "text.color":"#182e44",
                         "axes.labelcolor":"#253e54", "xtick.color":"#334e64", "ytick.color":"#334e64"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 3.9), layout="constrained")
    p = np.load(HERE/"profiles.npy")
    x = json.loads((HERE/"gate.json").read_text())["bin"]
    sm = np.mean([np.roll(p, i, axis=1) for i in range(-8, 9)], axis=0)
    ms = (np.arange(p.shape[1])-x)*714.464/p.shape[1]
    for v, label, c in zip(sm, ("Higher half", "Lower half"), ("#005fa3", "#d56a16")):
        a.plot(ms, 100*(v/np.median(v)-1), lw=1.6, color=c, label=label)
    a.axvspan(-2.7962, 2.7962, color="#627181", alpha=.18, label="Voltage gate")
    a.set(xlim=(-55, 55), ylim=(-.2, 5), xlabel="Time relative to the selected peak (ms)",
          ylabel="Power above folded median (%)")
    a.set_title("Recorded pulse · first 16 rotations", loc="left", fontweight="bold", pad=12)
    a.legend(frameon=False, loc="upper right", fontsize=9)
    with (HERE/"sensitivity.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    for k, color, marker in zip((2, 4, 8), ("#005fa3", "#d56a16", "#17836b"), ("o", "s", "^")):
        series = [r for r in rows if int(r["order"]) == k and r["signal"] == r["receiver"] == "moving"]
        b.plot(np.arange(4), [int(r["exact"]) for r in series], marker=marker, lw=2,
               label=f"{k} sectors", color=color, markersize=6)
    b.set(xlim=(-.13, 3.16), ylim=(-3, 68), yticks=[0, 16, 32, 48, 64],
          xlabel="Added amplitude / background RMS", ylabel="Exact transfers out of 64")
    b.set_xticks(np.arange(4), ["2×", "4×", "8×", "16×"])
    b.set_title("Injected grid · fitted angular rate", loc="left", fontweight="bold", pad=12)
    b.legend(frameon=False, loc="upper left", fontsize=9)
    for ax in (a, b):
        ax.grid(axis="y", color="#dfe7ef", linewidth=.7)
        ax.set_axisbelow(True)
    fig.savefig(HERE/"pulse_grid.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    build()
