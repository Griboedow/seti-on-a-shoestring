"""Redraw the HD 61518 diagnostic from two small tables."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INK, TEAL, ORANGE, GRAY = "#112d45", "#067577", "#bd552a", "#50697e"


def main():
    d = pd.read_csv(HERE/"persistence.csv")
    counts = pd.read_csv(HERE/"words.csv").groupby("ones")["count"].sum()
    assert counts.sum() == 705 and counts[0]+counts[6] == 537
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 5.25), gridspec_kw={"width_ratios": [1.18, 1]})
    fig.subplots_adjust(left=.079, right=.972, top=.7, bottom=.205, wspace=.26)
    fig.text(.028, .925, "Why a star can look like it sends six-bit words", color=INK,
             fontsize=18, weight="bold")
    fig.text(.029, .859, "HD 61518   /   Six additional TESS sectors   /   Each bit marks brightness above or below a local trend.",
             color=GRAY, fontsize=11)
    for ax in (a, b):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#aebeca")
        ax.tick_params(axis="both", length=0, pad=6, labelsize=10, colors=GRAY)
        ax.grid(axis="y", color="#e1e9ed")
        ax.set_axisbelow(True)
    a.set_title("Even parity also passes at other durations", fontsize=11.6, weight="bold",
                color=INK, loc="left", pad=14)
    for _, v in d.groupby("sector"):
        v = v.sort_values("minutes")
        a.plot(v.minutes, v.loss, color="#98b9bd", lw=1.2, marker="o", ms=3, alpha=.7)
    by = d.groupby("minutes").loss.median()
    a.plot(by.index, by, color=TEAL, lw=2.6, marker="o", ms=6)
    a.axhline(.18, color=ORANGE, ls=(0, (4, 2)), lw=1.3)
    a.text(6.7, .191, "18% cutoff", color=ORANGE, fontsize=9, va="bottom")
    a.set_ylim(0, .51)
    a.set_xlim(6.2, 25.2)
    a.set_xticks(by.index, ["7.3", "11.3", "15.3", "19.3", "23.78"])
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.set_ylabel("Words failing even parity", color=GRAY)
    a.set_xlabel("Assumed minutes per bit", color=GRAY, labelpad=8)
    b.set_title("At 23.78 minutes, 537 words are constant", fontsize=11.6, weight="bold",
                color=INK, loc="left", pad=14)
    b.bar(counts.index, counts, width=.74, color=[TEAL]+["#91abbc"]*5+[TEAL])
    for i, n in counts.items():
        b.text(i, n+7, str(n), ha="center", color=INK, weight="bold", fontsize=10)
    b.set_ylim(0, max(305, counts.max()+40))
    b.set_xticks(range(7))
    b.set_xlabel("Number of ones in a six-bit word", color=GRAY, labelpad=8)
    b.set_ylabel("Word count", color=GRAY)
    b.text(3, 202, "000000 and 111111\nalways have even parity.", fontsize=10.4,
           color=TEAL, ha="center", va="center", weight="bold")
    fig.text(.028, .032, "Left  ·  Thin lines show individual sectors. The dark line shows their median.      Right  ·  All 705 checked words at the original duration.",
             fontsize=9.3, color=GRAY)
    fig.savefig(HERE/"parity.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
