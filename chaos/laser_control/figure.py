"""Display the preselected 15 Hz delays and readout-noise sensitivity."""
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT/"scratch"/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

blue, teal, red, yellow, dark = "#276399", "#037564", "#a54840", "#a26a00", "#1a303d"
scores = pd.read_csv(ROOT/"scores.csv")
s = scores[scores.hz == 15]
noise = pd.read_csv(ROOT/"noise.csv")
noise = noise[(noise.hz == 15) & (noise.read_noise == .1)]
fig = plt.figure(figsize=(12, 5.2), facecolor="white")
fig.text(.04, .92, "A later sample reveals more of the drive", fontsize=20, weight="bold", color=dark)
fig.text(.04, .855, "15 Hz circuit   /   Two held-out portions of the same applied waveform   /   Balanced sign accuracy",
         fontsize=11, color="#475b65")
a = fig.add_axes([.19, .21, .29, .47])
b = fig.add_axes([.605, .21, .345, .47])
for ax in (a, b):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7, colors=dark)
    ax.set_axisbelow(True)
fig.text(.04, .745, "Measured voltages", fontsize=13, weight="bold", color=dark)
fig.text(.567, .745, "Modeled extra noise at both ports", fontsize=13, weight="bold", color=dark)
rows = [("Chaotic setting now", "chaos2", "initial", red),
        ("Chaotic at 130 ms", "chaos2", "chosen", blue),
        ("Periodic at 130 ms", "periodic", "chosen", yellow),
        ("Drive at 70 ms", "drive", "chosen", teal)]
for i, (_, mode, col, color) in enumerate(rows):
    x = s.loc[s["mode"] == mode, col].to_numpy()
    a.plot([x.min(), x.max()], [i, i], color=color, lw=2)
    a.scatter(x, [i, i], s=41, color=color, edgecolor="white", linewidth=.5)
    a.text(max(x.max()+.021, .518), i, f"{100*x[0]:.1f} / {100*x[1]:.1f}%", va="center", color=color, fontsize=10)
a.set(xticks=[.5, .65, .8, .95], xlim=(.4, 1.075), ylim=(3.55, -.55))
a.set_yticks(range(4), [r[0] for r in rows])
a.grid(axis="x", color="#e1e6e9")
a.axvline(.5, color="#88969e", linestyle="--", lw=1.1)
a.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
for mode, ms, label, color, marker in [
    ("drive", 70, "Drive at 70 ms", teal, "o"),
    ("periodic", 130, "Periodic at 130 ms", yellow, "s"),
    ("chaos2", 130, "Chaotic at 130 ms", blue, "o"),
    ("drive", 0, "Drive now", red, "s")]:
    t = noise[(noise["mode"] == mode) & (noise.delay_ms == ms)]
    u = t.groupby("input_noise").correct.mean()
    b.plot(np.arange(4), u, color=color, marker=marker, lw=1.8, label=label, ms=7 if mode == "periodic" else 4.5, markeredgewidth=.6,
           markeredgecolor="white")
b.set(xlim=(-.13, 3.13), ylim=(.49, .757), yticks=np.arange(.5, .76, .05))
b.set_xticks(range(4), ["0", "10", "50", "200"])
b.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
b.grid(axis="y", color="#e1e6e9")
b.set_xlabel("Added input noise (mV RMS)", labelpad=8, fontsize=10, color=dark)
b.legend(loc="upper right", fontsize=8.5, ncol=1, frameon=False, handlelength=1.8, labelcolor=dark)
fig.text(.04, .036, "Left  ·  No added noise.    Right  ·  Mean over both portions, 100 mV readout noise and the same gain for input error as for signal.",
         fontsize=9.7, color="#465d69")
fig.savefig(ROOT/"response.png", dpi=145)


