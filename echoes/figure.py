"""Plot the frozen-lag comparison and empirical sensitivity."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.ticker import PercentFormatter

blue="#126795";red="#B84F24";ink="#162B3E";grey="#516578";rule="#DFE8ED"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":ink,"axes.titlecolor":ink,
    "xtick.color":grey,"ytick.color":grey,"axes.labelcolor":grey,"axes.edgecolor":rule,
    "axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,"axes.axisbelow":True})
fig=plt.figure(figsize=(13.6,6.6))
fig.text(.035,.925,"The strongest early flare delays faded in later TESS data",fontsize=21,weight="bold")
fig.text(.035,.866,"Each field's delay was chosen from 51 possibilities in the first two years. No delay was refitted on later flares.",fontsize=12,color=grey)
a=fig.add_axes([.20,.26,.282,.455])
b=fig.add_axes([.594,.26,.36,.455])
fig.text(.035,.765,"Did the same delay recur?",size=14,weight="bold")
fig.text(.57,.765,"Could the search recover a known echo?",size=14,weight="bold")
v=pd.read_csv("validation.csv").sort_values("early_score")
y=np.arange(len(v))
def label(name):
    return " ".join(name.replace("V* ","").split()).replace("-4257","−4257")
a.hlines(y,v.late_score,v.early_score,lw=2.6,color="#C1D3DE")
a.axvline(0,color="#96AAB9",lw=1,ls="--")
a.scatter(v.early_score,y,s=59,color=blue,zorder=3,label="Early")
a.scatter(v.late_score,y,s=59,color=red,marker="D",zorder=3,label="Later")
a.set_xlim(-1.3,2.95);a.set_ylim(-.5,len(v)-.5)
a.set_yticks(y,[f"{label(r.name)}   {r.lag_min} min" for r in v.itertuples()],fontsize=10.4)
a.set_xticks([-1,0,1,2])
a.set_xlabel("Stacked response score",labelpad=7)
a.grid(axis="x",color=rule)
a.legend(loc="upper left",bbox_to_anchor=(-.04,-.215),frameon=False,ncol=2,columnspacing=1.5,handletextpad=.2)
r=pd.read_csv("recovery.csv")
for off,clr,marker,name in [(0.,blue,"o","Even-minute lag"),(.5,red,"D","Odd-minute lag")]:
    d=r.loc[r.offset_bins==off]
    b.plot(d.ratio,d.fraction,color=clr,marker=marker,lw=2.5,ms=6.5,label=name)
b.set_xscale("log");b.set_xlim(.0008,.125);b.set_ylim(-.04,1.05)
b.set_yticks([0.,.25,.5,.75,1.]);b.yaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
b.set_xticks([.001,.003,.01,.03,.1],["0.1%","0.3%","1%","3%","10%"])
b.set_xlabel("Echo amplitude relative to the original flare",labelpad=7)
b.set_ylabel("Fraction recovered",labelpad=8)
b.grid(axis="y",color=rule)
b.legend(loc="upper left",bbox_to_anchor=(-.04,-.215),frameon=False,ncol=2,columnspacing=1.,handletextpad=.4)
for ax in [a,b]:ax.tick_params(which="both",length=0,pad=6)
fig.text(.035,.052,"Left, 128 early and 189 later flare windows. Right, simulated copies in the same windows, on or halfway between two-minute samples.",size=10.1,color=grey)
fig.savefig("echo_check.png",dpi=150)
