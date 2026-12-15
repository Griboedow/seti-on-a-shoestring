"""Plot the split search and two controls in the actual K2 target pixels."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from search import prepare
from sources import CACHE

INK, GRAY, GRID = "#182C3E", "#4D6274", "#DAE3EA"
BLUE, RUST, TEAL, BAND = "#176F9B", "#BF5829", "#007667", "#FAE3AE"
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":11, "text.color":INK,
    "xtick.color":GRAY, "ytick.color":GRAY, "axes.labelcolor":GRAY, "axes.edgecolor":GRID,
    "axes.spines.top":False, "axes.spines.right":False, "axes.spines.left":False,
    "axes.axisbelow":True})
fig = plt.figure(figsize=(14,7.7))
fig.text(.04,.925,"The early TRAPPIST-1 alignment signal did not repeat",fontsize=21,weight="bold")
fig.text(.04,.875,"Planet d was behind c during the strongest early pattern. Six later windows at the predicted geometry showed no clear excess.",
         fontsize=11.8,color=GRAY)
fig.text(.04,.790,"Seven directions had enough coverage",fontsize=14,weight="bold")
fig.text(.04,.740,"Arrows point from the more distant planet to the nearer one.",fontsize=10.4,color=GRAY)
fig.text(.52,.790,"What caused the largest excursions?",fontsize=14,weight="bold")
a = fig.add_axes([.115,.268,.335,.415])
base = pd.read_csv("scores.csv").query("eligible").pivot(index="direction", columns="segment", values="z").sort_values("early")
y = np.arange(len(base))
a.hlines(y,base.early,base.late,lw=2.8,color="#B6C7D3")
a.axvline(0,color="#7A8E9D",lw=1,ls="--")
a.scatter(base.early,y,s=63,color=BLUE,label="Before gap",zorder=4)
a.scatter(base.late,y,s=53,color=RUST,marker="D",label="After gap",zorder=4)
a.set_ylim(-.5,len(base)-.5)
a.set_xlim(-2.7,2.9)
a.set_xticks(np.arange(-2,3))
a.set_yticks(y,[k.replace(">"," → ") for k in base.index],fontsize=12)
a.get_yticklabels()[-1].set_weight("bold")
a.get_yticklabels()[-1].set_color(INK)
a.grid(axis="x",color=GRID)
a.tick_params(length=0,pad=7)
a.set_xlabel("Brightness score relative to shifted light curves",labelpad=9)
a.legend(loc="upper center",bbox_to_anchor=(.5,-.232),ncol=2,frameon=False,handletextpad=.3,columnspacing=1.5)
t, raw, mask, _, _ = prepare()
with np.load(CACHE/"diagnostic_pixels.npz") as result:
    compact = result["compact"]
    valid = result["usable"] & mask
events = pd.read_csv("pixel_checks.csv")
for i,(link,title,limits,ticks) in enumerate([
    ("d>b","d → b   •   A diffuse change across the detector stamp",[-9,63],[0,20,40,60]),
    ("b>c","b → c   •   A flare peaked 40 minutes before the window",[-18,440],[0,200,400])]):
    row = events.loc[events.direction == link].iloc[0]
    ax = fig.add_axes([.583,.556-i*.268,.368,.143])
    fig.text(.52,.727-i*.268,title,fontsize=11.3,weight="bold")
    x = (t-row["first"])*1440.
    use = (x > -65) & (x < 55)
    ax.axvspan(0,(row["last"]-row["first"])*1440,color=BAND,zorder=0)
    for s,cl in [(raw,BLUE),(compact,TEAL)]:
        value = np.where(valid,s/1e4,np.nan)
        ax.plot(x[use],value[use],lw=1.55,color=cl)
    ax.set_xlim(-60,50)
    ax.set_xticks([-60,-40,-20,0,20,40])
    ax.set_ylim(limits)
    ax.set_yticks(ticks)
    ax.set_ylabel("Excess (%)",labelpad=6,fontsize=10)
    ax.grid(axis="y",color=GRID)
    ax.tick_params(length=0,pad=5,labelsize=9.8)
    if i == 1:
        ax.set_xlabel("Minutes from the start of the alignment window",labelpad=6,fontsize=10.5)
handles = [Line2D([0],[0],color=BLUE,lw=2.6,label="Pipeline"),Line2D([0],[0],color=TEAL,lw=2.6,label="Compact aperture"),
           Patch(facecolor=BAND, label="Alignment")]
fig.legend(handles=handles,loc="center",bbox_to_anchor=(.75,.143),ncol=3,frameon=False,fontsize=10.1,
           columnspacing=1.35,handlelength=1.8,handletextpad=.5)
fig.text(.04,.044,"K2 campaign 12  •  88,408 usable one-minute samples  •  The two aperture measurements on the right use the same exposures.",
         fontsize=10.2,color=GRAY)
fig.savefig("alignment_check.png",dpi=145)
