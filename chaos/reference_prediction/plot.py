"""Measured receiver costs on the laboratory and Kepler backgrounds."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE = "#1E638D"
RUST = "#BF512D"
INK = "#14334A"
FAINT = "#52677B"
TEAL = "#167464"


def chart():
    comp = pd.read_csv(HERE/"comparison.csv")
    comp = comp[comp.horizon == 1]
    periodic = pd.read_csv(HERE/"ordinary.csv")
    sky = pd.concat([pd.read_csv(HERE/(s+"_receivers.csv")).assign(stage=s) for s in "BC"])
    sky = sky[(sky.horizon == 1) & (sky.channel == "sap")]
    names = pd.read_csv(HERE/"sample.csv").drop_duplicates("kic").set_index("kic").name
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": FAINT, "ytick.color": INK})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios": [1.1, 1]})
    fig.subplots_adjust(left=.18, right=.95, top=.73, bottom=.22, wspace=.52)
    fig.text(.028, .925, "A useful prediction advantage on a laser did not repeat in starlight",
             fontsize=16, weight="bold")
    fig.text(.028, .86, "One-step forecasts   /   Equal-prior 10% bit error target   /   Two later sections per source",
             fontsize=11, color=FAINT)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=5)
        ax.grid(axis="x", color="#DFE7EB", lw=.8)
        ax.set_axisbelow(True)
        ax.set_ylim(-.6, 4.65)
    a.set_title("Attenuation needed in the laboratory replay", fontsize=11, weight="bold", loc="left", pad=10)
    labels = ["Known random table", "Learned periodic signal", "Laser, local model",
              "Laser, linear model", "Unknown random host"]
    for i, stage in enumerate("BC"):
        r = comp[comp.stage == stage].iloc[0]
        rep = periodic[(periodic.stage == stage) & (periodic.model == "period256")].d10.iloc[0]
        x = np.array([r.known, rep, r.local, r.linear, r.random])*100
        y = 4-np.arange(5)+(.15 if i == 0 else -.15)
        color = (BLUE, RUST)[i]
        a.barh(y, x, height=.245, color=color)
        for t, u in zip(x, y):
            a.text(t+1, u, f"{t:.1f}", va="center", color=color, fontsize=8.5, weight="bold")
        frame = sky[sky.stage == stage].pivot(index="kic", columns="family", values="d10")
        gain = 100*(1-frame.local/frame.linear)
        b.scatter(gain, y, color=color, marker=("o", "D")[i], s=40,
                  label="Section "+stage, edgecolors="white", linewidths=.6, zorder=5)
    a.set_yticks(4-np.arange(5), labels)
    a.set_xticks([0, 20, 40, 60])
    a.set_xlim(0, 71)
    a.set_xlabel("Depth in percent, lower is better", labelpad=9)
    b.set_title("Kepler gain over linear prediction", fontsize=11, weight="bold", loc="left", pad=10)
    b.set_yticks(4-np.arange(5), [names[k] for k in frame.index])
    b.axvline(0, c=FAINT, lw=.9)
    b.axvline(20, c=TEAL, lw=1.5, ls="--")
    b.set_xlim(-10, 23)
    b.set_xticks([-10, 0, 10, 20])
    b.text(19, 4.15, "Required gain", color=TEAL, fontsize=9, ha="right")
    b.set_xlabel("Relative reduction in depth (%)", labelpad=9)
    b.legend(loc="center right", bbox_to_anchor=(.86, .41), frameon=False, handletextpad=.3, fontsize=9)
    fig.text(.028, .04, "Laboratory replay adds 1% log-gain noise. Kepler uses measured aperture flux. All known test bits were simulated.",
             color=FAINT, fontsize=9.8)
    fig.savefig(HERE/"receiver.png", facecolor="white", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    chart()
