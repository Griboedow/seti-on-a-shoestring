"""Illustrate the most nearly perpendicular crossing with full plot margins."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from geometry import ROOT, field
from matplotlib.patches import Circle, Rectangle
from motion import make_orbit, track


def main():
    e = pd.read_csv(ROOT / "returns.csv")
    chosen = e[(e.day1 > 35) & (e.day2 < 696) & (e.stable == 256)].nlargest(1, "angle")
    event = next(chosen.itertuples())
    r = field().set_index(["source_id_f", "source_id_b"]).loc[(event.front, event.back), :]
    earth, _ = make_orbit()
    t1, t2 = event.day1, event.day2
    p = track(r, t1, earth)
    ink, sub, first, second, cloud = "#172943", "#52647b", "#0867ae", "#007766", "#c04a16"
    plt.rcParams.update(
        {
            "text.color": ink,
            "axes.labelcolor": sub,
            "xtick.color": sub,
            "ytick.color": sub,
            "font.size": 11,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 6.6))
    fig.subplots_adjust(left=0.085, right=0.98, bottom=0.18, top=0.81, wspace=0.31)
    fig.text(0.04, 0.925, "One line of sight crosses the same point twice", size=19, weight="bold")
    fig.text(
        0.04,
        0.868,
        f"Gaia DR3 forecast    /    {t2 - t1:.1f} days apart    /    {event.angle:.1f}° between tracks    /    {event.radius:.1f} au from the foreground star",
        color=sub,
    )
    for ax, lim, title, ticks in [
        (a, (-1.22, 0.91), "Earth’s orbit bends the path", [-1, -0.5, 0, 0.5]),
        (b, (-0.26, 0.26), "Where could an orbiting cloud go?", [-0.2, -0.1, 0, 0.1, 0.2]),
    ]:
        ax.set_aspect("equal")
        ax.set(
            xlim=lim,
            ylim=lim,
            xticks=ticks,
            yticks=ticks,
            xlabel="East offset (au)",
            ylabel="North offset (au)",
        )
        ax.set_title(title, fontsize=13, loc="left", pad=11, weight="bold")
        ax.grid(color="#e2e8ee", linewidth=0.75)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color("#ccd6e0")
        for start, end, c in [
            (t1 - 35, t1 + 35, first),
            (t1 + 35, t2 - 35, "#9babbc"),
            (t2 - 35, t2 + 35, second),
        ]:
            times = np.linspace(start, end, 500)
            xy = track(r, times, earth) - p
            ax.plot(*xy.T, color=c, lw=2.6, solid_capstyle="round")
        for time, c in [(t1, first), (t2, second)]:
            steps = np.array([17, 21]) if ax is a else np.array([6, 8])
            x, y = track(r, time + steps, earth) - p
            ax.annotate(
                "",
                y,
                x,
                arrowprops={"arrowstyle": "-|>", "mutation_scale": 19, "color": c, "lw": 2},
            )
        ax.scatter(0, 0, c=ink, s=49, zorder=6, edgecolors="white", linewidth=1)
    a.add_patch(Rectangle((-0.26, -0.26), 0.52, 0.52, color=ink, fill=False, lw=1, ls="--"))
    a.text(0.81, -0.43, "13 Jan 2028", color=first, ha="right", weight="bold")
    a.text(-0.31, 0.58, "10 Sep 2028", color=second, ha="right", weight="bold")
    b.add_patch(Circle((0, 0), 0.05, facecolor=ink, alpha=0.09))
    b.add_patch(Circle((0, 0), 0.05, edgecolor=ink, facecolor="none", ls="--"))
    for sign in [1, -1]:
        phase = sign * 2 * np.arcsin(event.drift / (2 * event.radius))
        center = (p[0] + 1j * p[1]) * (np.exp(1j * phase) - 1)
        xy = center.real, center.imag
        b.plot([0, xy[0]], [0, xy[1]], color=cloud, ls=":", lw=1.6)
        b.add_patch(Circle(xy, 0.05, facecolor=cloud, alpha=0.13))
        b.add_patch(Circle(xy, 0.05, edgecolor=cloud, facecolor="none", lw=1.5))
        b.plot(*xy, marker="+", ms=9, color=cloud)
    b.text(-0.24, 0.207, "At return", color=cloud, weight="bold")
    b.text(0.24, -0.219, "At return", color=cloud, weight="bold", ha="right")
    b.text(-0.235, 0.065, "Start", color=ink, weight="bold")
    b.annotate("", (-0.045, 0.032), (-0.155, 0.07), arrowprops={"arrowstyle": "-", "color": ink})
    fig.text(
        0.04,
        0.061,
        "The dashed square is enlarged at right. Both possible orbit directions are shown for one model cloud.",
        size=10,
        color=sub,
    )
    fig.text(
        0.04,
        0.027,
        "Cloud radius 0.05 au   /   face-on orbit around 0.5 solar masses   /   first pass through the center   /   geometry only",
        size=10,
        color=sub,
    )
    fig.savefig(ROOT / "loop.png", dpi=180, facecolor="white")


if __name__ == "__main__":
    main()
