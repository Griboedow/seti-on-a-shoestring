"""Render the anchor and injection comparison from the saved tables."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
anchors = pd.read_csv(root / "anchors.csv")
sens = pd.read_csv(root / "sensitivity.csv")
det = sens.loc[sens.flux == "det"]
cut = det.cut.iloc[0]
blue, gold, dark, muted = "#006974", "#B65217", "#183348", "#506773"
plt.rcParams.update({"axes.spines.right": False, "axes.spines.top": False,
                     "axes.spines.left": False, "text.color": dark, "axes.labelcolor": dark,
                     "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": muted})
fig, (a, b) = plt.subplots(1, 2, gridspec_kw={"width_ratios":[1.45, 1]}, figsize=(11,4.6))
fig.subplots_adjust(left=.085, right=.97, top=.74, bottom=.22, wspace=.28)
fig.text(.04,.90,"HD 139139    /    Do K2 dip spacings recur in TESS?",fontsize=17,weight="bold")
fig.text(.04,.836,"The reported 2025 dip sets the timing. Only other predicted dips contribute to the score.",
         fontsize=11, color=muted)
for ax in [a, b]:
    ax.grid(axis="y", color="#E5ECEF")
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)
a.set_title("17 possible matches have enough coverage", loc="left", fontsize=11, weight="bold")
a.axhline(cut, color=gold, lw=1.5, ls="--")
a.text(1,cut+.07,f"Control threshold   {cut:.2f}",color=gold,fontsize=10)
a.axhline(0,color=muted, lw=.9)
for i, v in zip(anchors.anchor_event, anchors.det):
    if np.isfinite(v):
        a.vlines(i,0,v,color=blue,lw=1.5)
        a.scatter(i,v,s=36,color=blue)
    else:
        a.scatter(i,-1.15,s=24,color=muted,marker="x")
a.annotate("Best   0.51",(10,.51),(11.3,.75),fontsize=10,color=blue)
a.set(xticks=[1,4,8,12,16,20,24,28],xlim=(0,29),ylim=(-1.32,1.8),
      xlabel="K2 event matched to the TESS dip",ylabel="Median depth ratio")
b.set_title("Recovery at each injected depth",loc="left",fontsize=11,weight="bold")
for k, (site, label, color) in enumerate([("actual","At reported time",blue),("shifted","At shifted times","#92BFCA")]):
    table = det.loc[det.location == site]
    x = np.arange(4) + (k-.5)*.36
    y = 100 * table.recovered/table.eligible
    b.bar(x, y, width=.33, color=color, label=label)
    if k == 0:
        for i, count, h in zip(x,table.recovered,y):
            b.text(i,h+3,f"{count}/17",fontsize=9,ha="center",color=blue)
b.set(xticks=range(4),xticklabels=["0×","1×","2×","5×"],ylim=(0,120),yticks=[0,25,50,75,100],
      xlabel="Depth relative to K2",ylabel="Recovered (%)")
b.legend(frameon=False, loc="upper left", fontsize=9, handlelength=1)
fig.text(.04,.028,"×  Fewer than four measurable companion dips.   |   TESS Sector 91, QLP detrended flux. Shifted trials overlap.",
         fontsize=9,color=muted)
fig.savefig(root / "repeat.png",dpi=140)
