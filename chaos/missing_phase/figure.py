"""Display the stipulated dropout and the two different resource comparisons."""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from replay import HERE

d = json.loads((HERE/"results.json").read_bytes())
ink, teal, rust, gray = "#142d42", "#00776e", "#c25427", "#647a94"
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.5, "text.color":ink,
                     "axes.labelcolor":ink, "xtick.color":ink, "ytick.color":ink,
                     "axes.edgecolor":"#b9c9d4"})
fig = plt.figure(figsize=(11.6, 5.3), facecolor="white")
fig.text(.04, .92, "One phase kick with the third reading missing", weight="bold", fontsize=18)
fig.text(.04, .858, "Synthetic commands on measured Nançay polarization angles  ·  16 µs per step", fontsize=11, color=gray)
a = fig.add_axes([.055, .23, .365, .49])
a.set(xlim=(-.48, 3.48), ylim=(-1.5, 1.8))
a.axis("off")
a.set_title("Only three readings enter the decision", fontsize=11.5, loc="left", weight="bold")
a.plot([0,3], [.24]*2, color="#a8bdc7", lw=1.6, zorder=-1)
for j, label in enumerate(["+2", "−3", "0", "+1"]):
    blank = j == 2
    a.scatter(j,.24,s=540, color="white" if blank else ink, edgecolor=gray if blank else ink,
              linewidth=1.8, zorder=2)
    a.text(j,.24,label,va="center",ha="center",color=gray if blank else "white",weight="bold")
    a.text(j,-.23, f"{16*j} µs",va="center",ha="center")
    a.text(j,-.64, "Blank" if blank else f"$q_{j}$", color=gray if blank else ink,
           fontsize=11,va="center",ha="center")
a.annotate("Kick ±5.625°", xy=(1.34,.31), xytext=(1.34,1.3), color=rust,
           weight="bold", ha="center", arrowprops=dict(arrowstyle="-|>", color=rust, lw=1.4))
a.text(1.5,-1.25,"$R=2q_0-3q_1+q_3$",fontsize=14,ha="center")
b = fig.add_axes([.525, .235, .436, .46])
b.set_title("Both frequency sets correct on retained packets", loc="left", weight="bold", fontsize=11.5, pad=18)
b.set(xlim=(.65,1.01),ylim=(-.45,2.52),xticks=np.arange(.7,1.001,.1),yticks=[2,1,0],
      yticklabels=["B1", "B2", "B3"])
b.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
b.tick_params(length=0,pad=7)
for sp in b.spines.values():
    sp.set_visible(False)
b.grid(axis="x",color="#e2ebef", linewidth=.9,zorder=-2)
for i, key in enumerate(["B1","B2","B3"]):
    row = d[key]["late"]
    x, y = [row["primary"][m]["accuracy"] for m in ("passive", "doubler")]
    pos = 2-i
    b.plot([x,y],[pos,pos], lw=2,color="#adbcc8",zorder=1)
    for j,(f,c) in enumerate([(x,gray),(y,teal)]):
        b.scatter(f,pos,s=70,color=c,zorder=3)
        b.text(f+(.012 if j else -.012),pos,f"{f:.1%}",color=c,weight="bold",
               ha="left" if j else "right",va="center",fontsize=10)
    b.scatter(row["conjugate"]["accuracy"],pos-.15,color=rust,s=45,zorder=3,marker="^")
for x, name, color, marker in [(.058,"Passive rotation, three reads", gray,"o"),
                               (.366,"Negative doubling, three reads",teal,"o"),
                               (.704,"Phase reversal, four reads",rust,"^")]:
    b.scatter(x,.10,s=50,color=color,marker=marker,transform=fig.transFigure,clip_on=False)
    fig.text(x+.016,.10,name,color=color,va="center",fontsize=10,weight="bold")
fig.savefig(HERE/"gap.png", dpi=155)
