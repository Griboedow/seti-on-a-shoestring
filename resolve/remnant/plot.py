"""Show the shared-wave sensitivity and the original projection decomposition."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
navy, teal, amber = "#203549","#007a73","#b95721"
pool = pd.read_csv(ROOT/"pooled.csv").query("group=='all' and not field").iloc[:5]
pieces = pd.read_csv(ROOT/"decomposition.csv").query("cut=='r15' and not field")
assert pool.cut.tolist()==["none","nearest","r10","r15","r20"]
plt.rcParams.update({"font.size":11,"text.color":navy,"axes.labelcolor":navy,
                     "xtick.color":navy,"ytick.color":navy,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.spines.left":False})
fig,(a,b) = plt.subplots(1,2,figsize=(11.7,4.7))
fig.subplots_adjust(left=.207,right=.97,top=.75,bottom=.22,wspace=.56)
fig.text(.032,.93,"LHS 1817   /   How much does the W2 projection depend on damaged pixels?",
         weight="bold",fontsize=15)
fig.text(.032,.864,"2014–24   •   Original catalog fluxes   •   Projection onto the 2010 phase as a percentage of mean flux",fontsize=11)
for ax in [a,b]:
    ax.grid(axis="x",color="#dce4e8")
    ax.set_axisbelow(True)
    ax.spines["bottom"].set_color("#9caebb")
    ax.tick_params(length=0,pad=7)
    ax.axvline(0,color=navy,lw=1)
a.set_title("Refit after removing scans",weight="bold",loc="left",pad=10)
a.set_xlim(-.115,1.05)
a.set_ylim(-.5,4.5)
for y,(_,r) in zip(range(4,-1,-1),pool.iterrows()):
    color = amber if r.cut=="r15" else teal
    a.plot([r.low*100,r.high*100],[y,y],lw=3,color=color,solid_capstyle="round")
    a.scatter([r.cosine*100],[y],s=86,color=color,zorder=3,edgecolor="white",lw=1)
a.set_yticks(range(4,-1,-1),[f"{i}   ·   {n} scans" for i,n in zip(
    ["No veto","Nearest","1 pixel","1.5 pixels","2 pixels"],pool.scans)])
a.get_yticklabels()[3].set_color(amber)
a.get_yticklabels()[3].set_weight("bold")
b.set_title("Original fit split at 1.5 pixels",weight="bold",loc="left",pad=10)
b.set_xlim(0,1.05)
j = np.arange(4)[::-1]
b.barh(j,pieces.kept*100,color=teal,height=.53,label="Retained")
b.barh(j,pieces.flagged*100,left=pieces.kept*100,color=amber,height=.53,label="Flagged")
b.set_yticks(j,["Early even","Early odd","Late even","Late odd"])
for y,t in zip(j,pieces.full):
    b.text(t*100+.02,y,f"{t*100:.2f}%",va="center",fontsize=10)
b.set_ylim(-.5,3.5)
fig.text(.207,.072,"Shared wave, central 95% of visit resamples",fontsize=10)
b.legend(ncol=2,loc="upper left",bbox_to_anchor=(0,-.165),frameon=False,borderaxespad=0,fontsize=10)
fig.savefig(ROOT/"masks.png",dpi=145)
