"""Show the separation in apparent rotation measure with the pulse at zero."""

import matplotlib.pyplot as plt
import pandas as pd

from inputs import HERE

ink = "#152f49"
copper = "#b54c22"
teal = "#007b73"
grey = "#516b7f"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#bed0db",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9,
    }
)
spectra = pd.read_csv(HERE / "rotation.csv.gz")
m = pd.read_csv(HERE / "faraday.csv").set_index("band")
fig, axes = plt.subplots(1, 2, figsize=(11, 4.7))
fig.subplots_adjust(left=0.075, right=0.975, bottom=0.245, top=0.735, wspace=0.15)
for ax, band in zip(axes, ["UHF", "S"], strict=True):
    low = band == "UHF"
    pulse = m.loc[band, "pulse_rm"].iloc[0]
    ax.axvspan(-221, -214, facecolor="#d9efee", edgecolor="none")
    ax.axvline(-214, color=grey, ls=":", lw=1.4, label="Predicted offset  −214")
    for key, label, color, style in [
        ("pulse", "Main pulse", ink, "-"),
        ("early", "Fringe before pulse", teal, "-"),
        ("late", "Fringe after pulse", copper, "--"),
    ]:
        y = spectra[f"{band}_{key}"]
        ax.plot(
            spectra.rm - pulse, y / y.max(), label=label, color=color, ls=style, lw=1.7
        )
    ax.set_ylim(0, 1.08)
    ax.set_xlim((-280, 65) if low else (-490, 450))
    ax.set_xticks(
        [-250, -200, -150, -100, -50, 0, 50] if low else [-400, -200, 0, 200, 400]
    )
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    if low:
        ax.set_ylabel("Power relative to each peak")
    ax.set_title(
        "MeerKAT UHF    ·    544–1088 MHz"
        if low
        else "MeerKAT S    ·    1750–2625 MHz",
        loc="left",
        size=10,
        fontweight="bold",
        pad=8,
    )
fig.text(
    0.075,
    0.912,
    "The moving fringe is separated from the pulse in Faraday rotation",
    size=14,
    fontweight="bold",
)
fig.text(
    0.075,
    0.845,
    "The shaded interval marks the opposite of the published 214–221 rad/m² range for the source.",
    size=10,
    color=grey,
)
fig.text(
    0.525,
    0.13,
    "Rotation measure relative to the main pulse (rad/m²)",
    ha="center",
    size=10,
)
handles, labels = axes[0].get_legend_handles_labels()
order = [1, 2, 3, 0]
fig.legend(
    [handles[i] for i in order],
    [labels[i] for i in order],
    loc="lower center",
    bbox_to_anchor=(0.5, 0.018),
    ncol=4,
    frameon=False,
    handlelength=2.7,
    columnspacing=2.8,
)
fig.savefig(HERE / "faraday.png", dpi=160)
