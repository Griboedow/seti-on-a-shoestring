"""Show which observations could preserve echo shape and their measured rank."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from reduce import HERE

dark = "#1e3549"
blue = "#086880"
copper = "#ac471e"
gray = "#a8b7c1"
plt.rcParams.update(
    {
        "text.color": dark,
        "axes.labelcolor": dark,
        "xtick.color": dark,
        "ytick.color": dark,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": gray,
        "font.size": 10,
    }
)
fig, (left, right) = plt.subplots(
    1, 2, figsize=(11.4, 4.85), gridspec_kw={"width_ratios": [1.4, 1]}
)
fig.subplots_adjust(left=0.085, right=0.97, bottom=0.245, top=0.75, wspace=0.31)
fig.text(
    0.04,
    0.905,
    "A reflected pulse survives longest at the turns of the orbit",
    weight="bold",
    size=16.5,
)
fig.text(
    0.04,
    0.835,
    "PSR J1719−1438 showed no excess profile distortion at either turn.",
    size=11.2,
)
d = pd.read_csv(HERE / "visits.csv")
for tag, label, color in [
    ("other", "Other sessions", "#8da4b3"),
    ("reference", "Nearby exposures", blue),
    ("target", "Target", copper),
]:
    q = d[d.role == tag]
    left.scatter(
        q.phase,
        100 * q.median_power,
        color=color,
        s=12 if tag != "target" else 24,
        alpha=0.72 if tag != "target" else 1,
        label=label,
        lw=0,
    )
left.set_yscale("log")
left.set(
    xlim=(0, 1),
    ylim=(0.0001, 12),
    xticks=[0, 0.25, 0.5, 0.75, 1],
    xlabel="Orbital phase from the ascending node",
    ylabel="Pulsed profile power retained (%)",
)
left.set_yticks(
    [0.0001, 0.001, 0.01, 0.1, 1, 10],
    labels=["0.0001", "0.001", "0.01", "0.1", "1", "10"],
)
left.set_title("Model for 474 actual integrations", loc="left", size=12, weight="bold")
for x in [0.25, 0.75]:
    left.axvline(x, color=copper, alpha=0.4, lw=0.8, ls="--", zorder=-1)
left.legend(
    loc="lower center",
    bbox_to_anchor=(0.5, -0.455),
    frameon=False,
    ncol=3,
    fontsize=9.0,
    handletextpad=0.1,
    columnspacing=1.2,
)
r = pd.read_csv(HERE / "results.csv")
right.set_title("Measured profile discrepancies", loc="left", size=12, weight="bold")
right.axvline(0.5, ls="--", color=gray, lw=1)
for j, (band, receiver) in enumerate([(0, "820 MHz"), (1, "L band")]):
    for k, (clock, description) in enumerate(
        [("primary", "at turns"), ("eighth", "+⅛ orbit"), ("quarter", "+¼ orbit")]
    ):
        result = r[(r.band == band) & (r.clock == clock)].iloc[0]
        y = 6 - j * 4 - k
        right.barh(
            y, result.fraction, height=0.58, color=copper if k == 0 else "#abc3cd"
        )
        right.text(
            0.015,
            y,
            receiver if k == 0 else description,
            va="center",
            weight="bold" if k == 0 else "normal",
            fontsize=9,
            color="white" if k == 0 else dark,
        )
        right.text(
            result.fraction + 0.012,
            y,
            f"{result.wins}/{result.comparisons}",
            va="center",
            fontsize=9,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.4},
        )
right.set(
    xlim=(0, 0.7),
    yticks=[],
    xlabel="Fraction worse than nearby exposures",
    xticks=[0, 0.25, 0.5],
)
right.spines["left"].set_visible(False)
fig.text(
    0.6,
    0.048,
    "Dashed line marks half. Ties count against the echo.",
    fontsize=9.2,
    color="#435d70",
)
fig.savefig(HERE / "reflector.png", dpi=145)
