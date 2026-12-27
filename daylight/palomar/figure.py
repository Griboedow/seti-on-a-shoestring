"""Replot stored nightly and six-hour samples with ground selection tests."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from verify import ROOT, read

BLUE = "#006570"
RED = "#af4b24"
INK = "#1d3043"


def main():
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.edgecolor": "#bfced7",
        }
    )
    fig = plt.figure(figsize=(11.6, 6.0), facecolor="white")
    grid = fig.add_gridspec(
        2,
        2,
        left=0.085,
        right=0.97,
        bottom=0.18,
        top=0.81,
        width_ratios=[1.65, 1.0],
        hspace=0.62,
        wspace=0.32,
    )
    bins = read("bins")
    tests = read("space")
    for j, (index, title) in enumerate(
        [
            (7, "Adjacent nights   /   26.4 h apart"),
            (3, "Known eclipsing binary   /   70.5 h apart"),
        ]
    ):
        ax = fig.add_subplot(grid[j, 0])
        prefix = "short_" if index == 7 else ""
        n = read(prefix + "nominations").set_index("rank").loc[index]
        s = read(prefix + "nights")
        d = s[(s.oid == n.oid) & (s.sector == n.sector)]
        mid = (n.btjd1 + n.btjd2) / 2
        ax.axvspan(-24, 24, color="#dce6ea", alpha=0.8)
        ax.axhline(100, lw=1, color="#92a5ae", ls="--")
        z = tests[(tests["rank"] == index) & (tests.ap == 0)]
        if (
            index == 7
            and len(z)
            and not z.support.iloc[0]
            and (ROOT / "edge.csv").exists()
        ):
            z = read("edge")
            z = z[(z.ap == 0) & (z["insert"] == 0) & z.support]
        if len(z) and z.baseline.iloc[0] > 0:
            b = bins[
                (bins["rank"] == index) & (bins.ap == 0) & (bins.grid == "middle")
            ].copy()
            b = b.set_index("k").reindex(range(-10, 10))
            ax.plot(
                (b.index + 0.5) * 6,
                100 * b.flux / z.baseline.iloc[0],
                "-o",
                lw=1.6,
                ms=4,
                color=BLUE,
            )
        else:
            ax.text(0.02, 0.08, "TESS unavailable", transform=ax.transAxes, color=BLUE)
        if index == 7:
            visits = read("visits")
            visits = visits[visits.ap == 0]
            ax.scatter(
                (visits.btjd - mid) * 24,
                100 * (1 - visits.tess_loss),
                s=34,
                marker="D",
                color="#673087",
                edgecolor="white",
                linewidth=0.8,
                zorder=6,
            )
        x = 24 * (d.hmjd - 0.5 * (n.t1 + n.t2))
        keep = abs(x) <= 60
        ax.errorbar(
            x[keep],
            100 * d.flux[keep],
            100 * d.error[keep],
            fmt="o",
            ms=6,
            capsize=3,
            color=RED,
            zorder=4,
        )
        ax.set_xlim(-60, 60)
        ax.set_xticks(np.arange(-48, 49, 24))
        ax.set_ylabel("Relative flux (%)")
        ax.set_title(title, loc="left", size=11, weight="bold", pad=8)
        if j:
            ax.set_xlabel("Hours from pair midpoint")
    ax = fig.add_subplot(grid[:, 1])
    for j, prefix in enumerate(["", "short_"]):
        d = read(prefix + "recovery").groupby("hours").sum()
        y = 100 * d.loss10 / d.trials
        pos = np.arange(3) + 0.19 * (2 * j - 1)
        ax.bar(
            pos,
            y,
            width=0.35,
            color=[BLUE, RED][j],
            label=["48–168 h spacing", "18–42 h spacing"][j],
        )
        for x, v in zip(pos, y):
            ax.text(x, v + 0.35, f"{v:.2f}%" if v else "0%", ha="center", fontsize=9)
    ax.set_xticks(np.arange(3), ["48 h", "72 h", "120 h"])
    ax.set_xlabel("Injected duration")
    ax.set_ylabel("Recovered trials (%)")
    ax.set_title(
        "Ground recovery of a 10% loss", loc="left", size=11, weight="bold", pad=8
    )
    ax.set_ylim(0, 20)
    ax.legend(loc="upper left", frameon=False)
    fig.text(
        0.085,
        0.933,
        "Two dim nights need not imply two dim days",
        size=18,
        weight="bold",
    )
    fig.text(0.085, 0.876, "Palomar nightly medians", color=RED, weight="bold")
    fig.text(0.302, 0.876, "TESS six-hour bins", color=BLUE, weight="bold")
    fig.text(0.48, 0.876, "◆  TESS at each visit", color="#673087", weight="bold")
    fig.text(0.68, 0.876, "Shading marks the 48 h test interval")
    fig.text(
        0.085,
        0.035,
        "Measurements use separate passbands and apertures. Recovery includes nominal sectors with no ground samples.",
        size=9,
    )
    fig.savefig(ROOT / "palomar.png", dpi=166)


if __name__ == "__main__":
    main()
