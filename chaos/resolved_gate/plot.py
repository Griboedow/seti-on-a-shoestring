"""Observed phases and the conditional timing stress on the same backgrounds."""
from pathlib import Path
import os

HERE = Path(__file__).resolve().parent
os.environ["MPLCONFIGDIR"] = str(HERE/"scratch"/"mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

a = pd.read_csv(HERE/"phases.csv")
s = pd.read_csv(HERE/"sensitivity.csv")
time = pd.read_csv(HERE/"timing.csv")
navy, teal, amber, grey, fog = "#14334a", "#04736a", "#ab4e16", "#586d80", "#dce6ea"
fig, (x, y) = plt.subplots(1, 2, figsize=(11.5, 4.65), width_ratios=(1.34, 1))
fig.subplots_adjust(left=.085, right=.95, top=.695, bottom=.22, wspace=.52)
fig.text(.032, .924, "MV Lyrae    /    The strongest word phase moved between sectors",
         fontsize=16, weight="bold", color=navy)
fig.text(.032, .85, "A word lasts 720 s. The receiver compares the two halves of each frame and tests 36 possible starting positions.",
         fontsize=10.4, color=grey)
for ax in [x, y]:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=navy, labelsize=9.4, pad=5)
    ax.set_axisbelow(True)
x.set_title("Measured light    ·    centered agreement", fontsize=11, loc="left", color=navy, pad=21, weight="bold")
x.grid(axis="y", color=fog)
x.axvline(19, color=grey, ls=":", lw=1.5)
for k, sector, col in [(2, 53, teal), (1, 54, grey), (0, 55, amber)]:
    df = a[(a.sector == sector) & (a.channel == "sap")]
    p = int(df.loc[df.centered.idxmax(), "phase"])
    x.plot(df.phase, df.centered, color=col, lw=1.5, label=str(sector))
    z = df.centered.max()
    x.scatter(p, z, s=36, color=col)
    x.text(p, z+.0016, str(p), color=col, ha="center", weight="bold", fontsize=10)
x.set_xlim(-.2, 35.2)
x.set_ylim(-.024, .031)
x.set_yticks([-.02, 0, .02])
x.set_xticks([0, 5, 10, 15, 20, 25, 30, 35])
x.set_xlabel("Starting position in 20 s samples", fontsize=10, color=navy)
x.legend(ncol=3, loc="lower left", bbox_to_anchor=(-.04, .84), frameon=False,
         columnspacing=1.5, handlelength=1.5, handletextpad=.4, fontsize=9.2, labelcolor=navy)
y.set_title("Simulated 2% dimming", fontsize=11, loc="left", color=navy, pad=21, weight="bold")
scores = [int(s[(s["mode"]=="alt") & (s.depth==.02)].blind.iloc[0]),
          int(time[time.case=="half"].blind.sum()), int(time[time.case=="barycentric"].blind.sum())]
y.grid(axis="x", color=fog)
y.barh([2, 1, 0], scores, color=[teal, grey, amber], height=.41)
y.set_yticks([2, 1, 0], ["On grid", "10 s late", "Barycentric"])
y.set_ylim(-.47, 2.5)
y.set_xlim(-.2, 42)
y.set_xticks(np.arange(0, 37, 9))
for at, value in zip([2, 1, 0], scores):
    y.text(value+1., at, str(value)+"/36", color=navy, weight="bold", va="center", fontsize=10)
y.set_xlabel("Trials passing all three sectors", fontsize=10, color=navy)
fig.text(.033, .045, "The same receiver and masks were used throughout. The barycentric test kept the simulated clock fixed in Solar System time.",
         fontsize=9.55, color=grey)
fig.savefig(HERE/"resolved.png", dpi=150)
