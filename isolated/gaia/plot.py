"""When could a second telescope have tested the twelve independent predictions?"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import datetime

import matplotlib.pyplot as plt
import pandas as pd
from astropy.time import Time
from matplotlib.dates import DateFormatter, YearLocator
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parent
BLUE = "#18638d"
INK = "#142c47"
RED = "#b6401f"
GRAY = "#8198a8"
TEAL = "#08765e"
GRID = "#d8e2eb"


def run():
    d = pd.read_csv(ROOT / "triggers.csv").merge(
        pd.read_csv(ROOT / "coverage.csv"), on=["source_id", "transit_id"]
    )
    p = d[d.test].sort_values("bjd").reset_index(drop=True)
    p["when"] = Time(p.bjd.to_numpy() + 2457000, format="jd", scale="tdb").to_datetime()
    s = pd.read_csv(ROOT / "sectors.csv")
    s20 = pd.read_csv(ROOT.parent / "january" / "sector.csv")
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.spines.top": False,
            "axes.spines.left": False,
            "axes.spines.right": False,
            "axes.edgecolor": GRAY,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.7), gridspec_kw={"width_ratios": [1.18, 1]})
    fig.subplots_adjust(left=0.085, right=0.97, top=0.74, bottom=0.22, wspace=0.31)
    fig.text(0.05, 0.915, "Which Gaia losses could TESS have seen?", weight="bold", size=19)
    fig.text(
        0.05,
        0.854,
        "2,448 selected stars   /   21 single G dips with seven or more rejections   /   12 with supporting colors",
        size=11,
    )
    a.set_title(
        "Ten fell before TESS science operations", loc="left", size=11, weight="bold", pad=12
    )
    start = pd.to_datetime(s["Start Time"]).min()
    end = pd.to_datetime(s["End Time"]).max()
    a.axvspan(start, end, alpha=0.12, color=BLUE, lw=0)
    a.axvspan(
        pd.to_datetime(s20["Start Time"]).min(),
        pd.to_datetime(s20["End Time"]).max(),
        color=RED,
        alpha=0.25,
        lw=0,
    )
    for i, c, label, style in [
        (slice(10), BLUE, "Before sector 1", "o"),
        (slice(10, 11), INK, "Between sectors 9 and 10", "s"),
        (slice(11, 12), RED, "During sector 20", "D"),
    ]:
        v = p.iloc[i]
        a.scatter(
            v.when,
            v.g_loss,
            color=c,
            label=label,
            s=55,
            marker=style,
            edgecolors="white",
            linewidth=0.65,
            zorder=3,
        )
    a.set_xlim(datetime.date(2014, 7, 1), datetime.date(2020, 5, 1))
    a.set_ylim(0, 0.35)
    a.xaxis.set_major_locator(YearLocator())
    a.xaxis.set_major_formatter(DateFormatter("%Y"))
    a.yaxis.set_major_formatter(PercentFormatter(1, 0))
    a.set_ylabel("G loss")
    a.text(datetime.date(2019, 4, 10), 0.317, "Sectors 1–19", ha="center", color=BLUE, fontsize=9)
    a.grid(color=GRID, axis="y")
    a.legend(loc="upper left", frameon=False, fontsize=9)
    b.set_title("Three bands in each visit", loc="left", size=11, weight="bold", pad=12)
    for k, color, title in [("g", INK, "G"), ("bp", BLUE, "BP"), ("rp", TEAL, "RP")]:
        b.scatter(
            p.index + 1 + {"g": -0.18, "bp": 0.0, "rp": 0.18}[k],
            p[k + "_loss"],
            c=color,
            marker={"g": "s", "bp": "o", "rp": "D"}[k],
            s={"g": 59, "bp": 44, "rp": 26}[k],
            edgecolors="white",
            linewidth=0.7,
            zorder=3,
            label=title,
        )
    b.axvspan(11.5, 12.5, color=RED, alpha=0.12, lw=0)
    b.set_xticks(range(1, 13))
    b.set(xlim=(0.5, 12.5), ylim=(0, 0.7), xlabel="Visit in date order", ylabel="Fractional loss")
    b.yaxis.set_major_formatter(PercentFormatter(1, 0))
    b.grid(color=GRID, axis="y")
    b.legend(loc="upper right", ncol=3, frameon=False, fontsize=9)
    b.annotate(
        "Color flags",
        (4, 0.61),
        (5.1, 0.51),
        color=INK,
        arrowprops={"arrowstyle": "-", "color": GRAY},
        size=9,
    )
    fig.text(
        0.05,
        0.074,
        "Shading marks the span of the original search and the separately tested sector 20. TESS coverage varies with sky position.",
        size=9,
    )
    fig.text(
        0.05,
        0.033,
        "The twelfth visit fell on 2 January 2020. Its Gaia losses in G, BP and RP were 17.9%, 18.3% and 17.7%.",
        size=9,
    )
    fig.savefig(ROOT / "dates.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    run()
