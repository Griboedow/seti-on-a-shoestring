"""Rebuild shutter.png from the locked simulated-word results, without raw data."""
import csv
import hashlib
import io
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#192f47", "#51677a", "#dbe3e9"
PATTERNS = {
    "constant": ("000000", "111111", "#47648b", "o"),
    "alternating": ("010101", "101010", "#00766d", "D"),
}
HOSTS = [
    ("laser", "Laser", "local", "Local vote"),
    ("8153411_sap", "MV Lyr", "gaussian", "Gaussian, SAP"),
]


def rows(filename):
    data = (HERE / filename).read_bytes().replace(b"\r\n", b"\n")
    pinned = json.loads((HERE / "results_lock.json").read_text())
    if hashlib.sha256(data).hexdigest() != pinned[filename]:
        raise ValueError(f"{filename} differs from the pinned results")
    return list(csv.DictReader(io.StringIO(data.decode("utf-8"))))


def schedules(ax):
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    ax.text(0, .94, "A    Simulated shutter words at 50% open time", size=14, weight="bold")
    ax.text(1, .94, "Each pair passes its first (0) or second (1) tick.",
            ha="right", color=MUTED, size=10)
    for x, label in [(.065, "Pattern"), (.216, "Word"), (.535, "Source tick  ·  color indicates open"),
                     (.887, "Gaps in ticks")]:
        ax.text(x, .785, label, ha="center", color=MUTED, size=10)
    centers = [.535 + (i // 2 - 2.5) * .074 + (i % 2 - .5) * .033 for i in range(12)]
    for i, x in enumerate(centers):
        ax.text(x, .668, str(i), ha="center", color=MUTED, size=9)
    for j, (name, (first, second, color, marker)) in enumerate(PATTERNS.items()):
        mid = .492 - j * .326
        ax.plot(.009, mid, marker, color=color, ms=7)
        ax.text(.028, mid, name.title(), va="center", color=color, weight="bold", size=11)
        for word, y in [(first, mid + .067), (second, mid - .067)]:
            ticks = [2 * k + int(bit) for k, bit in enumerate(word)]
            gaps = [b - a for a, b in zip(ticks, ticks[1:])]
            for x, label in [(.216, word), (.887, " ".join(map(str, gaps)))]:
                ax.text(x, y, label, ha="center", va="center", family="DejaVu Sans Mono", size=11)
            for i, x in enumerate(centers):
                ax.add_patch(Rectangle((x - .0155, y - .051), .031, .102,
                                       facecolor=color if i in ticks else "#e5ebf0"))


def scores(ax):
    results = rows("repeat.csv")
    exposure = {r["host"]: r for r in rows("exposure.csv")}
    ax.set(xlim=(41, 107), ylim=(-.55, 3.95))
    ax.spines[:].set_visible(False)
    ax.set_yticks([])
    ax.set_xticks(range(50, 101, 10), ["50%\nchance", "60%", "70%", "80%", "90%", "100%"])
    ax.tick_params(length=0, colors=MUTED, pad=5, labelsize=10)
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.axvline(50, color=MUTED, ls=(0, (3, 3)), lw=1.1)
    ax.set_axisbelow(True)
    left = ax.get_yaxis_transform()
    ax.text(-.485, 4.65, "B    Bit accuracy on held-out recordings", transform=left,
            size=14, weight="bold")
    for j, (name, (_, _, color, marker)) in enumerate(PATTERNS.items()):
        x = .53 + .227 * j
        ax.plot(x, 4.75, marker, transform=left, clip_on=False, color=color, ms=7)
        ax.text(x + .025, 4.75, name.title(), va="center", transform=left, size=10.5)
    for x, label in [(-.485, "Source / receiver"), (-.242, "Section"), (-.095, "Blocks")]:
        ax.text(x, 4.04, label, color=MUTED, size=9.5, transform=left,
                ha="left" if x < -.3 else "center")
    for j, (host, source, method, label) in enumerate(HOSTS):
        mid = 2.92 - 2.48 * j
        ax.text(-.485, mid + .07, source, transform=left, weight="bold", size=12)
        ax.text(-.485, mid - .35, label, transform=left, color=MUTED, size=10)
        for section, y in [("B", mid + .48), ("C", mid - .48)]:
            for x, value in [(-.242, section), (-.095, exposure[host][section])]:
                ax.text(x, y, value, transform=left, va="center", ha="center", size=11)
            points = []
            for name, (_, _, color, marker) in PATTERNS.items():
                row, = [r for r in results if r["host"] == host and r["method"] == method
                        and r["pattern"] == name and r["chosen"] == "True"]
                value = 100 * float(row[section])
                points.append(value)
                ax.plot(value, y, marker, color=color, ms=7, zorder=3)
                side = -1 if name == "constant" else 1
                ax.annotate(f"{value:.1f}%", (value, y), (side * 8, 0), textcoords="offset points",
                            va="center", ha="right" if side < 0 else "left",
                            bbox=dict(facecolor="white", edgecolor="none", pad=.6),
                            color=color, weight="bold", size=10)
            ax.plot(points, [y, y], color="#acbdc9", lw=1.5, zorder=2)


def main():
    plt.rcParams.update({"text.color": INK, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(10.6, 6.35))
    schedules(fig.add_axes([.036, .535, .928, .417]))
    scores(fig.add_axes([.339, .162, .625, .281]))
    fig.text(.036, .036, "Each 12-tick block was tested with both simulated words per pattern. "
             "Settings were fixed after calibration. Ties earned half credit.", color=MUTED, size=10)
    fig.savefig(HERE / "shutter.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
