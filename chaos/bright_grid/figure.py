"""Plot clock gaps and the sensitivity of the limiting four-sector test."""
import csv
import numpy as np
from exposure import data, selection, weights, HERE
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


def main():
    cm = ["#8495ae", "#087970"]
    plt.rcParams.update({"font.size": 10, "text.color": "#132c41", "axes.labelcolor": "#132c41",
                        "axes.edgecolor": "#b2bec6", "axes.spines.right": False, "axes.spines.top": False})
    fig = plt.figure(figsize=(11.6, 3.65))
    grid = fig.add_gridspec(3, 2, width_ratios=(1.45, 1), left=.065, bottom=.22, top=.8,
                            right=.97, hspace=.23, wspace=.48)
    frozen = selection()
    for i, (name, x, off) in enumerate(data()):
        panel = fig.add_subplot(grid[i, 0])
        w = weights(x, off)[0]
        cut = frozen[name]["cut"]
        for j, (lo, hi) in enumerate(((0, cut), (cut, len(w)))):
            t = np.arange(lo, hi+1)*.016
            panel.stairs(w[lo:hi], t, fill=True, lw=0., color=cm[j])
        panel.axvline(cut*.016, color="#314766", lw=.65, ls="--")
        panel.set(xlim=(0, 30), ylim=(0, 1.08), yticks=[0, 1])
        panel.set_ylabel(name, rotation=0, labelpad=13, va="center", weight="bold")
        if i < 2:
            panel.tick_params(labelbottom=False, bottom=False)
        else:
            panel.set_xlabel("Time in each burst window (ms)")
        if not i:
            panel.set_title("Weight on the original 16 µs grid", loc="left", weight="bold", pad=18)
            panel.legend(handles=[Patch(color=c, label=l) for c, l in zip(cm, ("Fit", "Test"))],
                         frameon=False, loc="lower right", bbox_to_anchor=(1.02, 1.04), ncol=2)
    with (HERE / "angles.csv").open(newline="") as f:
        scores = {r["scheme"]: float(r["two_1"]) for r in csv.DictReader(f)
                  if r["burst"] == "B3" and r["track"] == "sky" and r["m"] == "4"}
    panel = fig.add_subplot(grid[:, 1])
    panel.set_title("Four sectors in B3", loc="left", weight="bold", pad=18)
    for i, name in enumerate(("all_cells", "threshold", "full")):
        v = scores[name]
        panel.barh(2-i, v, color=["#6b7b91", "#55677d", cm[1]][i], height=.49)
        panel.text(min(v, .17)-.006, 2-i, f"{v:.3f}", va="center", ha="right", color="white", weight="bold")
    panel.axvline(.18, color="#bb4b27", ls="--", lw=1.6)
    panel.text(.174, 2.45, "0.18 cut", ha="right", va="bottom", color="#993b20")
    panel.set(yticks=[2, 1, 0], yticklabels=["All cells", "Bright only", "Weighted"], ylim=(-.6, 2.85),
              xlim=(0, .22), xlabel="Held-out two-step projection")
    fig.savefig(HERE / "coverage.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
