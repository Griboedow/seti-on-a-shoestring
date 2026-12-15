"""Show the transferred model beside the original stellar observations."""
import os
from data import HERE, Visit, visits
os.environ["MPLCONFIGDIR"] = str(HERE / "scratch" / "mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from detector import BINS, acquire, forecast, ranks, triples, validate
from inject import simulate


def main():
    tic = 260636511
    pair = [Visit.load(t.loc[tic]) for t in visits()]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
    fig.subplots_adjust(left=0.077, right=0.976, bottom=0.18, top=0.74, wspace=0.1)
    fig.text(0.077, 0.936, "Can a rule learned in sector 8 predict sector 38?",
             fontsize=16, fontweight="bold", color="#163047")
    fig.text(0.077, 0.875, "TIC 260636511   /   TESS two-minute photometry   /   "
             "One independently acquired clock per sector", fontsize=10, color="#435770")
    for ax, injected in zip(axes, (False, True)):
        a, b = [simulate(v, tic, i, "zigzag", 3000, "steady")[0] if injected else v
                for i, v in enumerate(pair)]
        first, fitted = forecast(a)
        test = validate(first, fitted, b, [1573, tic])
        assert test["passed"] == injected and first["form"] == "magnitude"
        _, y = acquire(b)
        x, j, target = triples(ranks(y, first["form"])[0])
        model = fitted[0][0]
        prediction = x@np.array(model["beta"]) + np.array(model["table"])[j]
        means = np.bincount(j, weights=prediction, minlength=BINS)/np.bincount(j, minlength=BINS)
        cloud = ax.scatter(x[:, 2], target, s=6, color="#1e7191", alpha=0.24, linewidths=0)
        line = ax.stairs(means, np.linspace(0, 1, BINS+1), baseline=None,
                         color="#c84b26", linewidth=2.3)
        ax.set_title(("Added 0.3% peak signal" if injected else "Original observations"),
                     fontsize=12, color="#152e46", loc="left", fontweight="bold", pad=10)
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Current absolute brightness rank")
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#9eb2bf")
        ax.tick_params(labelsize=9, colors="#435770")
        ax.xaxis.label.set_color("#435770")
    axes[0].set_ylabel("Next absolute brightness rank", color="#435770")
    fig.legend([cloud, line], ["Sector 38 transitions", "Mean prediction from sector 8 by rank bin"],
               frameon=False, loc="lower center", ncol=2, fontsize=9.5, markerscale=2.25)
    fig.savefig(HERE / "transfer.png", dpi=150, facecolor="white")


if __name__ == "__main__":
    main()
