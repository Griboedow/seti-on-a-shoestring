"""Visualize real-time measurements across the five unseen gain currents."""
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT/"scratch"/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import PercentFormatter

s = pd.read_csv(ROOT/"B_scores.csv")
t = s[(s.figure == 6) & (s.shift_ps == 0)]
r = s[(s.figure == 7) & (s.shift_ps == 0)]
fig, axes = plt.subplots(1, 2, figsize=(11.6, 5))
fig.subplots_adjust(left=.075, right=.97, top=.715, bottom=.22, wspace=.23)
dark, teal, purple, gold, grey = "#162d3c", "#036d72", "#734787", "#b2521c", "#506572"
fig.text(.032, .907, "A delayed spike can outlast the input pulse", fontsize=20, weight="bold", color=dark)
fig.text(.032, .836, "Excitable InP laser    /    4 ps optical pulses, 10 ns apart    /    Five held-out gain currents",
         fontsize=11, color=grey)
for a in axes:
    a.spines[:].set_visible(False)
    a.set_xticks(t.mA, [f"{v:.1f}" for v in t.mA])
    a.set_xlabel("Gain current (mA)", labelpad=9, color=dark)
    a.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    a.grid(axis="y", color="#dce4e6")
    a.tick_params(length=0, pad=6, colors=dark)
    a.set_axisbelow(True)
    a.set_xlim(49.30, 51.10)
left, right = axes
left.set_title("Output crossings after 8 dB attenuation", loc="left", fontsize=12, weight="bold", color=dark, pad=12)
left.set_ylim(-.045, 1.05)
left.plot(t.mA, t.trigger, "o-", color=teal, lw=2.3, label="250 ps later")
left.plot(t.mA, t.immediate, "s-", color=gold, lw=2, label="At injection")
left.legend(frameon=False, loc="center left", labelcolor=dark)
right.set_title("Accuracy for the 8 vs 10 dB choice", loc="left", fontsize=12, weight="bold", color=dark, pad=12)
right.set_ylim(.28, 1.05)
right.axhline(.5, color="#8f9fa8", ls=":", lw=1.2)
right.plot(r.mA, r.code_accuracy, "^--", color=purple, lw=1.5, label="Reconstructed output")
right.plot(t.mA, t.direct_input, "s-", color=gold, lw=2, label="Real-time input")
right.plot(t.mA, t.code_accuracy, "o-", color=teal, lw=2.3, label="Real-time output")
right.legend(frameon=True, facecolor="white", framealpha=1, edgecolor="none", loc="lower left", ncol=2, labelcolor=dark, fontsize=8.5, columnspacing=1.1)
fig.text(.032, .05, "Every setting used 100 real-time cycles per level or three reconstructed traces. Empty timing gates gave zero crossings.",
         fontsize=10, color=grey)
fig.savefig(ROOT/"pulse.png", dpi=140)


