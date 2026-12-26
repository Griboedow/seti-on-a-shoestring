"""Show the overlapping interpretations of the four radio peaks."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from retrieve import ROOT

DARK = "#142f43"
TEAL = "#006c72"
RUST = "#b24227"
BLUE = "#476f98"


def run():
    peaks = pd.read_csv(ROOT / "peaks.csv")
    orbit = pd.read_csv(ROOT / "orbit.csv")
    ql = peaks.iloc[:4]
    low = pd.read_csv(ROOT / "low.csv").iloc[:3]
    dates = pd.to_datetime(ql.start_utc)
    years = dates.dt.year + dates.dt.day_of_year/365.25
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.2), gridspec_kw={"width_ratios":[1., 1.15, .95]})
    fig.subplots_adjust(left=.065, right=.985, bottom=.26, top=.77, wspace=.34)
    fig.text(.028, .925, "LHS 1817    /    Four radio visits, two possible readings", color=DARK,
             fontsize=18, weight="bold")
    for ax, title in zip(axes, ["3 GHz by date", "Same visits by orbital phase", "145 MHz by pointing"]):
        ax.set_title(title, fontsize=12, weight="bold", color=DARK, loc="left", pad=12)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dde6ea")
        ax.tick_params(length=0, pad=5, colors=DARK)
        ax.spines[:].set_visible(False)
        ax.set_facecolor("#f6f9fa")
        ax.axhline(0, color="#9cadb6", lw=.9)
    for ax in axes[:2]:
        ax.set(ylim=(-.25, 12.35), yticks=range(0, 13, 3))
    axes[0].set_ylabel("Flux density (mJy)", color=DARK)
    axes[0].set(xlim=(2017, 2027), xticks=[2018, 2020, 2022, 2024, 2026])
    axes[0].set_xlabel("Year", color=DARK, labelpad=7)
    axes[0].plot(years, ql.peak, color=TEAL, lw=1.2, alpha=.5, ls="--")
    axes[0].errorbar(years, ql.peak,
        yerr=[ql.peak-orbit.measured_low, orbit.measured_high-ql.peak], fmt="o", c=TEAL, capsize=4)
    for x, y in zip(years, ql.peak):
        axes[0].text(x+.24, y+.55, f"{y:.2f}", color=TEAL, fontsize=10)
    axes[1].set(xlim=(.16, 1.07), xticks=[.25, .50, .75, 1.])
    axes[1].set_xlabel("Cycles from the 2010 infrared peak", labelpad=7, color=DARK)
    phi = np.linspace(.16, 1.07, 601)
    axes[1].plot(phi, 5+4.2*np.cos(2*np.pi*phi), color=RUST, lw=1.8)
    axes[1].text(.20, 10.7, "Example orbital wave", color=RUST, fontsize=10)
    for k, row in orbit.iterrows():
        axes[1].fill_between([row.start, row.end], row.measured_low, row.measured_high, color=TEAL, alpha=.24)
        axes[1].hlines(ql.peak[k], row.start, row.end, color=TEAL, lw=2.3)
        axes[1].text((row.start+row.end)/2, row.measured_high+.25, str(dates.dt.year[k]),
                     ha="center", color=TEAL, fontsize=9)
    ax = axes[2]
    ax.set(ylim=(-.25, 5), xlim=(-.5, 2.5), xticks=[0, 1, 2],
           xticklabels=["P089+59", "P094+59", "P091+62"])
    ax.tick_params(axis="x", labelsize=9)
    ax.set_xlabel("Separate LOFAR pointings", color=DARK, labelpad=7)
    ax.plot([-.5, 2.5], [low.predicted.mean()]*2, ls="--", color=RUST)
    ax.text(1, 4.36, "Steep spectrum prediction", color=RUST, ha="center", fontsize=10)
    ax.errorbar(range(3), low.peak, yerr=low.noise, fmt="o", capsize=4, c=BLUE)
    ax.scatter(range(3), low.upper, marker="v", color=BLUE, s=52)
    ax.text(1, 2.16, "Upper envelopes", color=BLUE, ha="center", fontsize=10)
    fig.text(.03, .10, "Left and center   ·   Conservative flux ranges allow 10% calibration errors and four local noise scales. "
             "Shading spans the tile times.", color=DARK, fontsize=10)
    fig.text(.03, .045, "Right   ·   Points show fixed-position measurements with one noise scale. "
             "Triangles include position and calibration allowances.", color=DARK, fontsize=10)
    fig.savefig(ROOT / "spectrum.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    run()
