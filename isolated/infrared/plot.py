"""Plot the frozen event list with actual matched and time-shifted measurements."""

from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter

from common import ROOT, read

BLUE = "#133351"
FAINT = "#dbe4e9"
GRAY = "#52697b"
TEAL = "#007469"
BROWN = "#a73d19"
LABEL = {
    "suspect": "Flagged dip",
    "clean": "Clean dip",
    "weak": "Weaker dip",
    "bright": "Brightening",
}


def chart():
    f = read("forecast.csv")
    t = read("tests.csv")
    # Keep control classes in the figure if there are few enough rows for the text to be legible.
    all_classes = len(f) <= 20
    if not all_classes:
        f = f[f["class"] == "suspect"]
    n = len(f)
    g = t[t.tic.isin(f.tic) & (t.days == 0)]
    h = t[t.tic.isin(f.tic) & (t.days != 0) & t.supported]
    height = 3.1 + max(2.0, n * 0.41)
    fig, axes = plt.subplots(1, 2, figsize=(10, height))
    fig.subplots_adjust(
        left=0.245, right=0.97, top=1 - 1.42 / height, bottom=1.20 / height, wspace=0.10
    )
    fig.text(
        0.029,
        1 - 0.34 / height,
        "Is the star also dim in visible light?",
        weight="bold",
        size=16,
        color=BLUE,
    )
    sub = f"{n} infrared predictions    /    {g.supported.sum()} usable TESS cadences    /    {g.passed.sum()} optical matches"
    fig.text(0.029, 1 - 0.65 / height, sub, color=BLUE, size=11)
    for ax, title in zip(axes, ["NEOWISE  •  Single exposures", "TESS  •  Two-minute exposures"]):
        ax.set_title(title, loc="left", color=BLUE, weight="bold", fontsize=11, pad=14)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=FAINT, lw=0.6)
        ax.axvline(0, color=GRAY, lw=0.85, zorder=1)
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.tick_params(axis="both", colors=BLUE, labelsize=9, length=0, pad=6)
        ax.set_ylim(n - 0.4, -0.6)
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    lo, hi = f[["loss1", "loss2"]].values.min(), f[["loss1", "loss2"]].values.max()
    axes[0].set_xlim(min(-0.03, lo - 0.035), max(0.25, hi + 0.035))
    v = t[t.tic.isin(f.tic) & t.supported]
    lim = max(0.063, 1.15 * v[["pdc_loss", "sap_loss"]].abs().max().max()) if len(v) else 0.063
    axes[1].set_xlim(-lim, lim)
    for j, row in enumerate(f.to_dict("records")):
        tic, kind = row["tic"], row["class"]
        y = g[g.tic == tic].iloc[0]
        z = h[h.tic == tic]
        left, right = axes
        for ax in axes:
            if j and kind != f["class"].iloc[j - 1]:
                ax.axhline(j - 0.5, c=FAINT, lw=1)
            if j % 2 == 0:
                ax.axhspan(j - 0.44, j + 0.44, color="#f7f9fa", zorder=-2)
        left.text(
            -0.625,
            j,
            LABEL[kind],
            ha="left",
            va="center",
            color=GRAY,
            size=9,
            transform=left.get_yaxis_transform(),
        )
        left.text(
            -0.03,
            j,
            f"{tic}",
            ha="right",
            va="center",
            color=BLUE,
            size=9,
            transform=left.get_yaxis_transform(),
        )
        left.plot([row["loss1"], row["loss2"]], [j, j], color=BROWN, lw=1.2)
        left.plot(row["loss1"], j, "o", ms=6, color=BROWN)
        left.plot(row["loss2"], j, "D", ms=5, color=BROWN, mfc="white")
        threshold = -0.05 if kind == "bright" else 0.05
        right.plot([threshold] * 2, [j - 0.39, j + 0.39], lw=1.5, color="#9b8240", zorder=1)
        if len(z):
            right.scatter(
                z.pdc_loss, j + z.days * 0.145, color="#aabac4", s=13, linewidths=0, zorder=2
            )
        if y.supported:
            right.plot(y.sap_loss, j - 0.08, "o", ms=6, color=TEAL)
            right.plot(y.pdc_loss, j + 0.08, "D", ms=5, color=TEAL, mfc="white")
        else:
            right.text(
                0.04,
                j,
                "Excluded by flag" if y.status == "quality" else y.status.replace("_", " "),
                color=GRAY,
                size=8.5,
                va="center",
                ha="left",
                transform=right.get_yaxis_transform(),
            )
    fig.text(0.029, 1 - 1.23 / height, "Prediction", color=BLUE, weight="bold", size=10)
    fig.text(0.233, 1 - 1.23 / height, "TIC", ha="right", color=BLUE, weight="bold", size=10)
    handles = []
    for color, label, marker, fill in [
        (BROWN, "W1", "o", True),
        (BROWN, "W2", "D", False),
        (TEAL, "Aperture", "o", True),
        (TEAL, "Corrected", "D", False),
        ("#aabac4", "Shifted, corrected", "o", True),
        ("#9b8240", "5% cut", "|", True),
    ]:
        handles.append(
            Line2D(
                [],
                [],
                ls="",
                marker=marker,
                ms=10 if marker == "|" else 5.2,
                color=color,
                mfc=color if fill else "white",
                label=label,
            )
        )
    fig.legend(
        handles=handles,
        ncol=6,
        frameon=False,
        bbox_to_anchor=(0.5, 0.57 / height),
        loc="center",
        fontsize=9.5,
        labelcolor=BLUE,
        columnspacing=1.4,
        handletextpad=0.3,
    )
    note = "Flux loss from each baseline. Positive values are dimmer. The two panels have different scales."
    fig.text(0.5, 0.145 / height, note, ha="center", color=BLUE, size=9.5)
    fig.savefig(ROOT / "timing.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    chart()
