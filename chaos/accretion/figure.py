"""Replot the phase and trajectory diagnostics from the two small result tables."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from survey import HERE, NAMES, read


def main():
    d = read("discovery.csv")+read("validation.csv")
    ink, sea, rust = "#18364a", "#047987", "#af492a"
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#a3acae")
        ax.tick_params(colors=ink, labelsize=9)
        ax.set_xticks(range(3), ["A · choose", "B · test", "C · test"])
        ax.set_xlim(-.15, 2.15)
        ax.grid(axis="y", color="#e6ecef")
        ax.set_axisbelow(True)
    a.set_title("Does the same clock recur?", loc="left", color=ink, weight="bold")
    b.set_title("Does phase improve the prediction?", loc="left", color=ink, weight="bold")
    a.set_ylabel("Absolute change from A (cycles)", color=ink)
    b.set_ylabel("Gain over best simpler table (bits / triple)", color=ink)
    a.axhline(.125, color=ink, lw=1, ls="--", label="Soft phase limit")
    a.axhline(.08, color=ink, lw=1, ls=":", label="Band difference limit")
    b.axhline(.025, color=ink, lw=1, ls="--", label="Required gain")
    for star in NAMES:
        rows = [r for r in d if r["star"] == star]
        color = {"velax1": sea, "cenx3": rust}.get(star, "#b8c2c9")
        if star in ("velax1", "herx1"):
            hue, name = (sea, "Vela X-1") if star == "velax1" else (rust, "Her X-1")
            for key, label, style in [("soft_error", "soft", "o-"), ("lag_error", "difference", "s:")]:
                a.plot([float(r[key]) for r in rows], style, color=hue, lw=1.8, ms=5,
                       label=name+" · "+label)
        label = {"velax1": "Vela X-1", "cenx3": "Cen X-3"}.get(star)
        b.plot([float(r["gain"]) for r in rows], "o-", color=color, ms=4 if label else 2,
               lw=1.9 if label else .9, zorder=4 if label else 1, label=label)
    a.set_ylim(-.009, .15)
    b.set_ylim(-.061, .031)
    a.legend(loc="upper center", bbox_to_anchor=(.5, -.11), ncol=2, fontsize=8, frameon=False)
    b.legend(loc="upper center", bbox_to_anchor=(.5, -.11), ncol=3, fontsize=8, frameon=False)
    fig.savefig(HERE / "phase.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
