"""Reproduce fusion.png from the published decisions tabulated by fusion.py."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#182f47", "#506579", "#dce4ea"
PURPLE, TEAL = "#724698", "#007669"
ZERO, ONE = "#527295", "#9ab2c6"
PANELS = [
    ("fig2b", "Fig. 2b", "Synchronized"),
    ("fig3b", "Fig. 3b", "Anti-synchronized"),
    ("fig2h", "Fig. 2h*", "Mismatched"),
]


def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def results():
    bounds = {r["panel"]: r for r in read("fusion_bounds.csv") if r["radius"] == "0"}
    counts = read("fusion_counts.csv")
    tables = {}
    for key, _, _ in PANELS:
        table = {r["red"] + r["cyan"]: (int(r["zeros"]), int(r["ones"]))
                 for r in counts if r["panel"] == key}
        assert sorted(table) == ["00", "01", "10", "11"]
        assert sum(map(sum, table.values())) == int(bounds[key]["n"])
        # A prediction of 1 misses all zeros in that row, and conversely.
        errors = [sum(pair[1 - ((rule >> int(bits, 2)) & 1)] for bits, pair in table.items())
                  for rule in range(16)]
        assert min(errors) == sum(map(min, table.values())) == int(bounds[key]["min_errors"])
        tables[key] = table
    return bounds, tables["fig3b"]


def comparisons(fig, bounds):
    fig.text(.037, .942, "A    Bit errors on the published laser traces", size=15, weight="bold")
    fig.text(.037, .894, "For each trace, we used the full answer key to select the best of all 16 fixed "
             "Boolean rules on the current red and cyan bits.", color=MUTED, size=10)
    ax = fig.add_axes([.245, .600, .715, .245])
    ax.set(xlim=(0, 51), ylim=(-.52, 2.52), yticks=[])
    ax.spines[:].set_visible(False)
    ticks = range(0, 41, 10)
    ax.set_xticks(ticks, [f"{t}%" for t in ticks])
    ax.tick_params(length=0, pad=4, colors=MUTED, labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, lw=.8)
    legend = [Patch(color=PURPLE, label="Decision from analog difference"),
              Patch(color=TEAL, label="Minimum for a fixed pair rule")]
    ax.legend(handles=legend, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.005),
              borderaxespad=0, borderpad=0, handlelength=1.5, columnspacing=3, frameon=False)
    for i, (key, panel, description) in enumerate(PANELS):
        y = 2 - i
        row = bounds[key]
        n = int(row["n"])
        for offset, label, size, weight, color in [
                (.16, panel, 11.5, "bold", INK), (-.18, description, 10, "normal", MUTED)]:
            ax.text(-.291, y + offset, label, transform=ax.get_yaxis_transform(),
                    va="center", size=size, weight=weight, color=color)
        for offset, field, color in [(.159, "difference_errors", PURPLE), (-.159, "min_errors", TEAL)]:
            count = int(row[field])
            rate = 100 * count / n
            ax.barh(y + offset, rate, height=.245, color=color)
            ax.text(rate + .47, y + offset, f"{rate:.1f}%  ({count}/{n})", ha="left",
                    va="center", color=color, size=10, weight="bold",
                    bbox=dict(facecolor="white", edgecolor="none", pad=.3))
    fig.text(.037, .531, "* Fig. 2h reuses intervals from the experiment. The plotted bits disagree with "
             "the pairing described in the paper.", color=MUTED, size=9.6)


def ambiguity(fig, table):
    fig.text(.037, .461, "B    How one bit pair can represent two commands", weight="bold", size=15)
    fig.text(.037, .417, "In Fig. 3b, each pair must map to a single answer. The smaller command count "
             "gives the fewest possible errors for that pair.", color=MUTED, size=10)
    ax = fig.add_axes([.037, .157, .926, .236])
    ax.set(xlim=(-91, 98), ylim=(-.55, 4.2))
    ax.axis("off")
    for x, label in [(-77, "Red / cyan"), (-28, "True command 0"),
                     (28, "True command 1"), (79, "Minimum errors")]:
        ax.text(x, 3.94, label, va="center", ha="center", size=10, color=MUTED)
    ax.vlines(0, -.49, 3.48, lw=1, color=INK)
    for y, bits in zip(range(3, -1, -1), sorted(table)):
        zeros, ones = table[bits]
        ax.text(-77, y, bits, family="DejaVu Sans Mono", ha="center", va="center",
                weight="bold", size=12)
        for direction, n, color in [(-1, zeros, ZERO), (1, ones, ONE)]:
            ax.barh(y, direction * n, height=.55, color=color)
            ax.text(direction * (n + 1.4), y, str(n), va="center",
                    ha="right" if direction < 0 else "left", size=11)
        ax.text(79, y, str(min(zeros, ones)), color=TEAL, weight="bold",
                va="center", ha="center", size=11.5)
    minima = [min(table[bits]) for bits in sorted(table)]
    a, b = table["11"]
    assert a == b
    fig.text(.037, .102, f"Pair 11 occurred {a + b} times. Either answer misses {min(a, b)} commands.",
             color=INK, size=10.5)
    fig.text(.962, .102, " + ".join(map(str, minima)) + f" = {sum(minima)} errors",
             ha="right", color=TEAL, weight="bold", size=12)


def main():
    plt.rcParams.update({"text.color": INK, "font.family": "DejaVu Sans", "font.size": 10})
    fig = plt.figure(figsize=(11.2, 7.65))
    bounds, table = results()
    comparisons(fig, bounds)
    ambiguity(fig, table)
    fig.text(.037, .036, "Decisions adapted from Spitz et al. (2021), doi:10.1038/s41467-021-23527-9, "
             "CC BY 4.0. We digitized the traces and derived the pair-rule bounds.",
             size=8.9, color=MUTED)
    fig.savefig(HERE / "fusion.png", facecolor="white", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
