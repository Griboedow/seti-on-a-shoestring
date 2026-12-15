"""Plot the measured selection spectrum and the first specified replay."""
import csv
from study import check, positions, trials, HERE
from search import P, robust, all_scores
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    check()
    gate = positions()
    strong = next(x for kind, amp, period, x in trials(gate, 0)
                  if (kind, amp, period) == ("refit", 16, 50))
    colors = ("#314766", "#007965", "#bf572c")
    plt.rcParams.update({"font.size": 10, "text.color": "#213447",
                         "axes.labelcolor": "#213447", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#b2bec6"})
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 3.75), width_ratios=(1.1, 1.1, 1.15))
    fig.subplots_adjust(left=.055, right=.985, bottom=.22, top=.8, wspace=.28)
    for i, (axis, data, name, color) in enumerate(zip(
            axes[:2], [gate[0], strong],
            ["Recorded peaks", "Injected 50-rotation word"], colors, strict=False)):
        scores = all_scores(robust(data[0])).min(axis=0)
        axis.axhline(0, color="#b2bec6", lw=.9)
        axis.plot(P, scores, lw=1.2, color=color)
        for k in ([119] if not i else [50, 100]):
            value = scores[k - 16]
            axis.scatter(k, value, s=22, color=color)
            axis.annotate(str(k), xy=(k, value), xytext=(0, 7), ha="center",
                          textcoords="offset points", color=color, weight="bold")
        axis.set(xlim=(15, 129), xticks=[16, 50, 75, 100, 128], xlabel="Trial period (rotations)")
        axis.set_ylim(top=axis.get_ylim()[1] + .12 * np.ptp(axis.get_ylim()))
        axis.set_title(name, loc="left", weight="bold", pad=15)
        axis.set_ylabel("Pooled score in A")
    ax = axes[2]
    with (HERE / "summary.csv").open() as f:
        rows = {(r["condition"], int(r["bins"]), int(r["input_period"])): r
                for r in csv.DictReader(f)}
    keys = [("refit", 16, 50), ("fitted", 16, 50), ("different_words", 16, 50),
            ("changing", 16, 0), ("refit", 16, 0)]
    xs = np.arange(len(keys))
    for k, (color, field, label) in enumerate(zip(colors[:2], ["any_clock", "any_shape"],
                                                   ["Period", "Period and shape"], strict=True)):
        y = [int(rows[key][field]) for key in keys]
        ax.bar(xs + (2*k - 1) * .19, y, width=.36, color=color, label=label)
        for x, val in zip(xs + (2*k - 1) * .19, y, strict=True):
            ax.text(x, val + .22, str(val), ha="center", color=color, fontsize=9)
    ax.set(ylim=(0, 15.5), yticks=[0, 3, 6, 9, 12], xticks=xs,
           xticklabels=["Before\nfit", "After\nfit", "New\nwords", "Changing\nperiod", "Random\nsigns"])
    ax.tick_params(axis="x", labelsize=9)
    ax.set_title("Passes in 12 strong replays", loc="left", weight="bold", pad=15)
    ax.legend(ncol=2, loc="upper left", frameon=False, fontsize=9)
    fig.savefig(HERE / "clock.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
