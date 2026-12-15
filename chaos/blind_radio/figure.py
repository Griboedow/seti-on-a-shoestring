"""Plot rank fractions of two fixed cells across each scan of the new blocks."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np

from search import HERE, read


def main():
    rows = read(HERE / "shared_clock.csv")
    fig, axes = plt.subplots(2, 1, figsize=(10, 5.8), sharex=True)
    fig.subplots_adjust(left=.1, right=.985, bottom=.16, top=.79, hspace=.51)
    fig.text(.10, .925, "The same 9.09 ms delay also stands out away from the targets",
             fontsize=16, fontweight="bold")
    fig.text(.10, .86, "Each mark is one scan. Higher positions mean a better rank among the tested clocks and frequency tiles.",
             fontsize=10)
    for tile, ax in enumerate(axes, 1):
        block = [r for r in rows if int(r["tile"]) == tile]
        ax.set_ylim(160, .0014)
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator([.01, .1, 1, 10, 100]))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, pos: f"{y:g}%"))
        ax.axhline(1, color="#666666", lw=1, ls="--", zorder=1)
        for i in range(7):
            ax.axvline(i+.5, color="#d5d9de", lw=.9, zorder=0)
        labels = []
        for direction, color, marker in [("target", "#006b76", "o"), ("comparison", "#b24600", "^")]:
            a = [r for r in block if r["direction"] == direction and r["rank"]]
            x = [i + (int(r["scan"])-2.5)*.136
                 for i in range(8) for r in block[i*6:i*6+6] if r in a]
            y = [100 * int(r["rank"]) / int(r["cells"]) for r in a]
            labels.append(f"{sum(v <= 1 for v in y)}/{len(y)} {direction}")
            ax.scatter(x, y, marker=marker, s=28, color=color, label=direction.title(), zorder=2)
        freq = {1:"1,545.59", 2:"1,542.66"}[tile]
        ax.set_title(f"{freq} MHz      Top 1%  ·  " + "   /   ".join(labels), loc="left", fontsize=11)
        ax.set_xlim(-.5, 7.5)
        ax.spines[["right", "top"]].set_visible(False)
        ax.tick_params(labelsize=9)
    axes[0].legend(loc="lower right", bbox_to_anchor=(1, 1.01), ncol=2, fontsize=9, frameon=False)
    axes[-1].set_xticks(np.arange(8), [r["star"][3:] for r in block[::6]])
    axes[-1].set_xlabel("HIP target for each six-scan sequence", labelpad=8)
    fig.text(.1, .018, "Dashed line marks the top 1%. The two frequency tiles overlap by half. Ranks are descriptive.", fontsize=9)
    fig.savefig(HERE / "shared_clock.png", dpi=150)


if __name__ == "__main__":
    main()
