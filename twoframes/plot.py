"""Display the radio-frequency grids in the only two surviving scans."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, MultipleLocator
import numpy as np
import pandas as pd

from sky import ROOT, scans
from screen import archive


def main():
    m = scans()
    f, _, _ = archive(m)
    hits = pd.read_csv(ROOT/"survivors.csv")
    trials = pd.read_csv(ROOT/"translations.csv", index_col="bin")
    teeth = pd.read_csv(ROOT/"comb.csv")
    ink, grey, red, blue = "#1a3347", "#83a1b4", "#bc401b", "#216288"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": ink, "ytick.color": ink, "axes.edgecolor": "#a9b5b9",
                         "axes.spines.right": False, "axes.spines.top": False})
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.65))
    fig.subplots_adjust(left=.067, right=.985, bottom=.185, top=.687, wspace=.36)
    fig.text(.04, .902, "All 23 radio pairs fell on grids of lines repeating every 1 kHz",
             fontsize=16.5, weight="bold")
    fig.text(.04, .823, "Matching lines", color=red, weight="bold")
    fig.text(.145, .823, "align with neighbouring hits when each frequency is divided by 1,000 Hz and only the remainder is plotted.")
    for ax, (k, pairs) in zip(axes, hits.groupby("scan")):
        r = m.loc[k]
        anchors = teeth[teeth.scan == k]
        lines = np.unique(pairs[["b", "g"]].to_numpy().ravel())
        v = f[r.start:r.stop]
        v = v[(v >= lines.min()-26_000) & (v <= lines.max()+26_000)]
        for y in anchors.anchor % 1000:
            ax.axhline(y, ls="--", color=red, lw=.9, zorder=1)
        ax.scatter(v*1e-6, v % 1000, s=10, color=grey, alpha=.9, lw=0, zorder=2)
        ax.scatter(lines*1e-6, lines % 1000, marker="D", s=28, color=red,
                   edgecolor="white", lw=.4, zorder=3)
        ax.set_ylim((0, 200) if r.hip == 11915 else (100, 550))
        ax.xaxis.set_major_locator(MultipleLocator(.1))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
        ax.set_title(f'HIP {r.hip:.0f}   ·   {len(pairs)} pairs', weight="bold", color=ink,
                     fontsize=11, loc="left", pad=11)
        ax.set_xlabel("Receiver frequency (MHz)", labelpad=8)
        ax.text(.03, .04, f"{anchors.confirmed.sum()} additional lines on the grids",
                transform=ax.transAxes, fontsize=9.4, color=ink)
    axes[0].set_ylabel("Remainder (Hz)", labelpad=6)
    ax = axes[-1]
    vals = trials.drop(0).after_stars
    counts = np.bincount(vals)
    ax.bar(np.arange(len(counts)), counts, color=grey, width=.8)
    observed = trials.loc[0].after_stars
    ax.axvline(observed, lw=2, color=blue)
    ax.text(observed+.5, counts.max()*1.14, f"Observed  {observed} stars", color=blue, va="top",
            weight="bold")
    ax.set_xticks(np.arange(0, len(counts), 2))
    ax.set_ylim(0, counts.max()*1.18)
    ax.set_title("1,024 shifted predictions", loc="left", weight="bold", fontsize=11,
                 color=ink, pad=11)
    ax.set_xlabel("Stars with a pair", labelpad=8)
    ax.set_ylabel("Control count")
    fig.savefig(ROOT/"grids.png", dpi=165)


if __name__ == "__main__":
    main()
