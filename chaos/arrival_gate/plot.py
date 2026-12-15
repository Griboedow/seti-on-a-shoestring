"""Detection and clock discrimination under continuous arrival phases."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.environ["MPLCONFIGDIR"] = str(HERE/"scratch"/"mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

s = pd.read_csv(HERE/"sensitivity.csv")
s = s[s["mode"] == "arrival"]
r = pd.read_csv(HERE/"replays.csv")
ink, grey, teal, amber, fog = "#15354b", "#586e81", "#04746c", "#ad4e19", "#dde6ea"
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.7))
fig.subplots_adjust(left=.072, right=.965, top=.68, bottom=.207, wspace=.34)
fig.text(.032, .924, "A repeating signal can fit both clocks", color=ink, fontsize=17, weight="bold")
fig.text(.033, .846, "Simulations on MV Lyrae's TESS measurements. Each test uses 36 messages at different start times across a 720 s word.",
         fontsize=10.4, color=grey)
for ax in [a, b]:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=ink, labelsize=9.4, pad=5)
    ax.set_axisbelow(True)
a.grid(axis="y", color=fog)
p = np.arange(len(s))
a.set_title("Trials passing all sectors", loc="left", fontsize=11, weight="bold", color=ink, pad=28)
for offset, key, label, c in [(-.18, "detections", "Detected", grey), (.18, "distinct", "Favored barycentric time", teal)]:
    a.bar(p+offset, s[key], width=.32, color=c, label=label)
    for x, y in zip(p+offset, s[key]):
        a.text(x, y+.7, str(y), fontsize=9.4, color=c, ha="center", weight="bold")
a.set_xticks(p, [f"{100*d:g}%" for d in s.depth])
a.set_ylim(-.2, 41)
a.set_yticks([0, 9, 18, 27, 36])
a.set_xlabel("Simulated target dimming", fontsize=10, color=ink, labelpad=5)
a.legend(loc="lower left", bbox_to_anchor=(-.025, .95), ncol=2, fontsize=9.5,
         frameon=False, handlelength=1, columnspacing=1.5, labelcolor=ink)
b.set_title("Clock comparison at 2% dimming", loc="left", fontsize=11, weight="bold", color=ink, pad=28)
b.set_xlim(-.109, .105)
b.set_ylim(-.04, .035)
b.set_yticks([-.03, 0, .03])
b.set_xticks([-.10, -.05, 0., .05, .10])
b.axhline(0, color=grey, lw=.9)
b.axvline(0, color=grey, lw=.9)
b.fill_between([0., .105], 0., .035, color="#e3f4ee")
for key, c, label, marker in [("arrival", teal, "Barycentric input", "o"), ("camera", amber, "Camera input", "^")]:
    df = r[(r["mode"] == key) & (r.depth == .02)]
    b.scatter(df.sap54, df.sap55, c=c, marker=marker, s=22, alpha=.9, label=label, linewidth=0)
b.set_xlabel("Sector 54 score difference", fontsize=10, color=ink, labelpad=5)
b.set_ylabel("Sector 55 score difference", fontsize=10, color=ink)
b.legend(loc="lower left", bbox_to_anchor=(-.04, .96), ncol=2, fontsize=9.5,
         frameon=False, handlelength=1, columnspacing=1.9, labelcolor=ink)
fig.text(.033, .044, "Right panel shows the barycentric score minus the camera score for aperture flux. Positive values on both axes are one requirement.",
         fontsize=9.35, color=grey)
fig.savefig(HERE/"arrival.png", dpi=150)
