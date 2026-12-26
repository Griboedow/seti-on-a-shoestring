"""Plot the frozen relations against both sets of centered visits."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from checks import HERE, Series, data

INK, MUTED = "#152e42", "#4b6478"
EARLY, LATE = "#197e91", "#bc4c21"


def plot():
    targets = {
        "V1043 Cen": ("orbit", "W2 orbital semiamplitude (%)", "Magnetic binary"),
        "C19.8": ("exchange", "W1 flux (%)", "Field comparison"),
    }
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.9), sharey=True)
    fig.subplots_adjust(left=.085, bottom=.24, top=.73, right=.965, wspace=.11)
    fig.text(.04, .92, "How well did the infrared predictions hold up?",
             fontsize=18, weight="bold", color=INK)
    for _, name, d, x, y in data():
        if name not in targets:
            continue
        test, xlabel, group = targets[name]
        ax = axes[list(targets).index(name)]
        t = (d - d[0]) / 365.25
        direction = np.cos(2*np.pi*t) >= 0
        halves = [Series(t[m], direction[m], x[m], y[m]) for m in (d < 58474, d >= 58494)]
        params, _ = halves[0].fit(test)
        ax.set_title(f"{name}   ·   {group}", loc="left", fontsize=13, color=INK, pad=12)
        ax.set(xlim=(-6.7, 6.7), ylim=(-18, 21), xticks=range(-6, 7, 2))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=MUTED)
        ax.set_facecolor("#f3f6f8")
        ax.axhline(0, color="#ccd7df")
        ax.axvline(0, color="#ccd7df")
        limits = np.array(ax.get_xlim())
        ax.plot(limits, limits * params[0], color=INK, lw=1.6)
        for i, (s, color, marker) in enumerate(zip(halves, (EARLY, LATE), ("o", "D"))):
            ax.scatter(100*s.x, 100*s.y, color=color, marker=marker, edgecolor="white",
                       linewidth=1.1, s=72, zorder=3)
            label = "Early" if i == 0 else "Late"
            ax.text(.02 + .49*i, -.32, f"{label} score   {s.evaluate(test, params):.3f}",
                    transform=ax.transAxes, color=color, weight="bold", fontsize=11)
        ax.set_xlabel(xlabel, labelpad=8, color=INK, fontsize=11)
    axes[0].set_ylabel("W2 mean flux (%)", labelpad=9, color=INK, fontsize=11)
    handles = [Line2D([], [], color=c, marker=m, lw=lw, markersize=7, label=l)
               for c, m, lw, l in [(EARLY, "o", 0, "Early visits"), (LATE, "D", 0, "Late visits"),
                                    (INK, "", 1.6, "Fixed prediction")]]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.03, .89),
               frameon=False, ncol=3, labelcolor=INK, fontsize=11)
    fig.text(.04, .025, "Each point is relative to the mean for its time span and scan direction, "
             "in units of the early median flux.", fontsize=10, color=MUTED)
    fig.savefig(HERE / "comparison.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    plot()
