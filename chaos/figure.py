"""Rebuild the pilot calibration figure from published scores only."""
from pathlib import Path
import os

HERE = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(HERE / "scratch/mpl"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    d = pd.read_csv(HERE / "shape_trials.csv")
    groups = [("tent", 1, 0, "Tent map", "1.0 rms, aligned"),
              ("copied_noise", 1, 0, "Copied noise", "1.0 rms, aligned"),
              ("tent", 1, .5, "Tent map", "1.0 rms, half-sample shift"),
              ("tent", .5, 0, "Tent map", "0.5 rms, aligned")]
    ink, gray, blue, teal, grid = "#182b3b", "#586777", "#3973aa", "#087467", "#dae2e8"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": ink,
                         "axes.labelcolor": gray, "xtick.color": gray})
    fig = plt.figure(figsize=(11.2, 5.4))
    fig.text(.025, .925, "A receiver can detect repeats and still miss the rule behind them",
             fontsize=16, weight="bold")
    fig.text(.025, .862, "Simulated envelopes added to Green Bank data from two fields   /   "
             "64 trials per row   /   349.5 µs per sample", fontsize=10.4, color=gray)
    bars = fig.add_axes((.257, .207, .284, .525))
    strip = fig.add_axes((.635, .207, .331, .525))
    rng = np.random.default_rng(4332)
    for ax in (bars, strip):
        ax.set_ylim(-.5, 3.5)
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.grid(axis="x", color=grid, linewidth=.75)
        ax.set_axisbelow(True)
        for y in (.5, 1.5, 2.5):
            ax.axhline(y, color=grid, lw=.7)
    bars.set_xlim(0, 70)
    bars.set_xticks([0, 16, 32, 48, 64])
    strip.set_xlim(-.16, .28)
    strip.set_xticks([-.1, 0, .1, .2])
    strip.axvline(.10, linestyle="--", color=teal, lw=1.5)
    fig.text(.257, .787, "Recovered out of 64", weight="bold", fontsize=11)
    fig.text(.635, .787, "Weaker of two target shape scores", weight="bold", fontsize=11)
    for i, (model, amplitude, shift, label, detail) in enumerate(groups):
        y = 3 - i
        s = d[(d.model == model) & (d.rms == amplitude) & (d.offset == shift)]
        assert len(s) == 64
        fig.text(.025, .207 + .525*(y+.56)/4, label, weight="bold", fontsize=11)
        fig.text(.025, .207 + .525*(y+.28)/4, detail, color=gray, fontsize=9.6)
        for dy, metric, color in [(+.15, "pair", blue), (-.15, "both", teal)]:
            count = s[metric].sum()
            bars.barh(y+dy, count, height=.205, color=color)
            bars.text(count+1.6, y+dy, str(count), va="center", color=color, weight="bold")
        strip.scatter(s.min_target, y + rng.uniform(-.24, .24, len(s)), s=16,
                      c=np.where(s.min_target >= .1, teal, gray), alpha=.68, linewidths=0)
    fig.text(.025, .083, "■  Pairs alone", color=blue, weight="bold")
    fig.text(.187, .083, "■  Pairs and tent rule", color=teal, weight="bold")
    fig.text(.635, .083, "Dashed line marks the 0.10 shape threshold.", color=gray, fontsize=9.5)
    fig.text(.025, .023, "Amplitudes are relative to the local rms before averaging. "
             "The full rule also checks both comparison pointings.", fontsize=9, color=gray)
    fig.savefig(HERE / "recovery.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
