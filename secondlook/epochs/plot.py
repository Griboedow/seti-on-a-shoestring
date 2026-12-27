"""Average occupancy per star on a single fixed OGLE-III phase grid."""

from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

from measure import HERE, np, pd, prepare


def chart():
    t = prepare()
    tests = pd.read_csv(HERE / "phase.csv")
    pairs = pd.read_csv(HERE / "contrasts.csv")
    q = t[t.source_id.isin(pairs.source_id)]
    hue = {"rejected": "#a23c1e", "accepted": "#007565", "prefilter": "#685695"}
    navy = "#172f47"
    labels = {
        "rejected": "Rejected from source mean",
        "accepted": "Accepted",
        "prefilter": "Pre-filtered",
    }
    fig = plt.figure(figsize=(9.4, 5.25))
    fig.subplots_adjust(left=0.085, right=0.97, top=0.75, bottom=0.15)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], wspace=0.22, hspace=0.35)
    fig.text(
        0.085,
        0.91,
        "Where Gaia flags fall on the OGLE eclipse clock",
        fontsize=16,
        color=navy,
        weight="bold",
    )
    fig.text(
        0.085,
        0.846,
        f"{len(pairs)} binaries with both flag classes   /   Each star has equal weight",
        color=navy,
        fontsize=11,
    )
    grid = np.arange(-9, 11) / 20
    axes = []
    for row, key in enumerate(["rejected", "accepted"]):
        g = q[q.state == key]
        b = np.floor((g.phi3 + 0.025) * 20) % 20
        b = np.where(b > 10, b - 20, b) / 20.0
        w = 1 / g.groupby("source_id").star.transform("size") / len(pairs)
        counts = np.array([w[b == val].sum() for val in grid])
        ax = fig.add_subplot(gs[row, 0])
        axes.append(ax)
        ax.bar(
            grid,
            counts,
            width=0.04,
            color=[hue[key] if x == 0 else "#adc1cd" for x in grid],
            zorder=2,
        )
        ax.set_xlim(-0.48, 0.53)
        up = max(counts.max() * 1.23, 0.08)
        ax.set_ylim(0, up)
        ax.set_yticks([0, 0.2, 0.4, 0.6] if up > 0.6 else [0, 0.025, 0.05, 0.075])
        ax.set_xticks([-0.25, 0, 0.25, 0.5], ["−0.25", "0", "+0.25", "+0.50"])
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0 if up > 0.6 else 1))
        ax.text(
            0, 1.04, labels[key], transform=ax.transAxes, color=hue[key], fontsize=10, weight="bold"
        )
        ax.text(
            1,
            1.04,
            f"{counts[9]:.2%} in primary window",
            ha="right",
            transform=ax.transAxes,
            color=navy,
            fontsize=9,
        )
        ax.grid(axis="y", color="#d6e0e6", lw=0.8, zorder=0)
        if row:
            ax.set_xlabel("Orbital phase from OGLE-III", color=navy, labelpad=9)
    ax = fig.add_subplot(gs[:, 1])
    axes.append(ax)
    ax.text(
        0,
        1.02,
        "Excess in primary window",
        transform=ax.transAxes,
        color=navy,
        fontsize=10,
        weight="bold",
    )
    ax.axvline(0, color="#96aab9", lw=1, zorder=1)
    for i, r in enumerate(tests.itertuples()):
        y = 3 - i
        title = ["OGLE-III", "Isolated only", "Pre-filter control", "OGLE-IV clock"][i]
        ax.text(-0.09, y + 0.29, f"{title}   ·   {r.stars} stars", fontsize=9.5, color=navy)
        ax.errorbar(
            r.contrast,
            y,
            xerr=[[r.contrast - r.low], [r.high - r.contrast]],
            color=hue[r.flag],
            fmt="o",
            ms=6,
            capsize=4,
            lw=2,
        )
    ax.set_xlim(-0.10, 0.83)
    ax.set_ylim(-0.45, 3.8)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.set_yticks([])
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_xlabel("Flagged minus accepted fraction", color=navy, labelpad=9)
    ax.grid(axis="x", color="#d6e0e6", lw=0.8, zorder=0)
    for ax in axes:
        ax.tick_params(labelsize=9, colors=navy, length=0, pad=5)
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#96aab9")
    fig.savefig(HERE / "phases.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    chart()
