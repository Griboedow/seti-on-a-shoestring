"""Produce a static scientific comparison from the saved numerical results."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import search as s

blue="#125F92"; orange="#BA491B"; ink="#162B3E"; quiet="#4B6577"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.titleweight":"bold","text.color":ink,"axes.labelcolor":quiet,"xtick.color":quiet,"ytick.color":quiet,"axes.titlecolor":ink,"axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,"axes.edgecolor":"#BACAD5","axes.axisbelow":True})
fig,axs=plt.subplots(2,2,figsize=(13.2,8.2))
fig.subplots_adjust(left=.079,right=.965,top=.785,bottom=.15,wspace=.20,hspace=.84)
def text(x,y,label,**kwargs):fig.text(x,y,label,**kwargs)
def style(ax):
    ax.tick_params(length=0,pad=7)
    ax.grid(axis="y",color="#E0E7EC",linewidth=.9)
def line(ax,y,color,late=False):
    ax.plot(np.arange(1,len(y)+1),y,color=color,lw=2.2,ls="--" if late else "-",marker="o" if not late else "s",markerfacecolor=color if not late else "white",ms=5.,alpha=.92)
    ax.set_xticks(np.arange(1,len(y)+1))
    ax.set_ylim(-.86,.86);ax.set_yticks([-.6,-.3,0,.3,.6])
    ax.axhline(0,color="#ABBDCA",lw=1,zorder=1)
    style(ax)
def names(x,y,a,b):
    text(x,y,a,color=blue,weight="bold",fontsize=11.6)
    text(x+.145,y,b,color=orange,weight="bold",fontsize=11.6)

text(.04,.94,"Testing two apparent matches in Kepler transit depths",fontsize=22,weight="bold")
text(.04,.892,"Each point shows the filtered, normalized mean change in transit depth at one position in the cycle.",color=quiet,fontsize=11.1)
names(.079,.837,"Kepler-543 b","Kepler-435 b")
p=pd.read_csv("profiles.csv").query("rank == 1")
for ax,part,name in zip(axs[0],["early","late"],["Early observations","Later observations"]):
    a,b=p[part+"_A"].to_numpy(),p[part+"_B"].to_numpy()
    line(ax,a,blue);line(ax,b,orange)
    ax.set_title(f"{name}     r = {a@b:+.3f}",loc="left",pad=9,fontsize=13.2)
    ax.set_xlabel("Position in the 11-transit cycle",labelpad=7)
axs[0,0].set_ylabel("Normalized change",labelpad=9)

names(.079,.432,"Kepler-718 b","Kepler-961 b")
info=pd.read_csv("exhaustive.csv").iloc[0]
raw,meta,_=s.load()
sets=s.prepare(raw,meta);keys=sets[7][0]
ax=axs[1,0]
for stage in [0,1]:
    group=s.make_profiles(raw,sets,stage)[7]
    a,b=s.normalize(group[[keys.index(info.KOI_A),keys.index(info.KOI_B)]])
    line(ax,a,blue,stage==1);line(ax,np.roll(b,int(info.roll_B_by)),orange,stage==1)
ax.set_title("Similar patterns in both time periods",loc="left",pad=9,fontsize=13.2)
ax.set_ylabel("Normalized change",labelpad=9)
ax.set_xlabel("Position in the 7-transit cycle",labelpad=7)
ax=axs[1,1]
d=pd.read_csv("phase_trials.csv.gz")["7"].to_numpy()
assert np.isclose(info.weakest_r,d[0])
counts,edges,patches=ax.hist(d[1:],bins=33,color="#A9C6D9",edgecolor="white",linewidth=.6)
for center,bar in zip((edges[1:]+edges[:-1])/2,patches):
    if center>=d[0]:bar.set_facecolor("#357C9B")
ax.axvline(d[0],color=orange,lw=2.3)
ax.annotate("Observed score  0.872",xy=(d[0],max(counts)*.81),xytext=(.045,.95),textcoords="axes fraction",va="top",fontsize=10,color=orange,arrowprops=dict(arrowstyle="-",color=orange),bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=2))
ax.set_title("58.7% of control runs matched or beat it",loc="left",pad=9,fontsize=13.2)
ax.set_xlabel("Best pair in each search, lowest of six correlations",labelpad=7,fontsize=10.4)
ax.set_ylabel("Control runs",labelpad=9)
style(ax)
text(.079,.069,"At lower left, solid lines show early observations and dashed lines show later ones. Both halves were used to select this pair.",fontsize=10,color=quiet)
text(.079,.044,"At lower right, each of 4,999 control runs repeated the full seven-transit search after randomly shifting the later profiles.",fontsize=10,color=quiet)
fig.savefig("kepler_check.png",dpi=150)

