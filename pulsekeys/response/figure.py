"""Draw the predeclared population sensitivity comparison."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent


def draw(summary, path):
    rows = summary["population_injections"]
    groups = sorted({(x["fraction"], x["treated"]) for x in rows})
    figs = plt.figure(figsize=(10.5, 5.2), dpi=150, facecolor="white")
    ink = "#183651"
    muted = "#4b6479"
    colors = ("#007e78", "#925073")
    figs.text(
        0.055,
        0.910,
        "How often did the test recover a simulated response?",
        fontsize=18,
        color=ink,
        weight="bold",
    )
    figs.text(
        0.055,
        0.846,
        "Each comparison uses the same pulsars, noise and injected amplitude.",
        fontsize=11,
        color=muted,
    )
    figs.legend(
        [Patch(color=c) for c in colors],
        ["Pulse-linked response", "Unrelated control"],
        loc="upper left",
        bbox_to_anchor=(0.045, 0.811),
        frameon=False,
        fontsize=10.6,
        ncol=2,
        labelcolor=ink,
        handlelength=1.3,
        columnspacing=2.2,
    )
    for i, (frac, count) in enumerate(groups):
        ax = figs.add_axes([0.110 + 0.458 * i, 0.224, 0.376, 0.422])
        ax.set_xlim(0, 100)
        ax.set_ylim(-0.5, 1.50)
        ax.set_title(
            f"{count} of {summary['eligible']} pulsars  (≈{frac:.0%})",
            loc="left",
            pad=12,
            fontsize=11.8,
            weight="bold",
            color=ink,
        )
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce3e9", linewidth=0.7)
        ax.set_yticks([1, 0], labels=["0.5 σ", "1.0 σ"])
        ax.set_xticks([0, 25, 50, 75, 100], labels=["0%", "25%", "50%", "75%", "100%"])
        ax.tick_params(axis="both", colors=muted, length=0, pad=6, labelsize=10)
        ax.spines[:].set_visible(False)
        for amt, y in ((0.5, 1.0), (1.0, 0.0)):
            for j, key in enumerate(("linked", "unrelated")):
                row = next(
                    r
                    for r in rows
                    if r["fraction"] == frac and r["amplitude"] == amt and r["key"] == key
                )
                x = 100 * row["recovery"]
                height = y + (0.17 if j == 0 else -0.17)
                ax.barh([height], [x], height=0.28, color=colors[j])
                inside = x > 78
                label = f"{x:.2f}%" if row["detections"] != row["draws"] else "100%"
                ax.text(
                    x + (-2 if inside else 2),
                    height,
                    label,
                    fontsize=10.2,
                    va="center",
                    ha="right" if inside else "left",
                    color="white" if inside else colors[j],
                    weight="bold",
                )
    figs.text(
        0.055,
        0.096,
        "Response amplitude is measured in robust noise scales (σ) of the early minus late intensity.",
        color=muted,
        fontsize=9.6,
    )
    figs.text(
        0.055,
        0.045,
        "Each bar summarizes 2,000 resampled populations from eight injection trials per source. Screening threshold p ≤ 0.0125.",
        color=muted,
        fontsize=9.0,
    )
    figs.savefig(path)
    plt.close(figs)


if __name__ == "__main__":
    draw(json.loads((HERE / "summary.json").read_text()), HERE / "sensitivity.png")
