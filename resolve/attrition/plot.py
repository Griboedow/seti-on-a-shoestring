"""Show all control tracks and how many exceeded the target at each veto."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parent
rank = pd.read_csv(ROOT/"ranks.csv").query("sample=='common'")
d = pd.read_csv(ROOT/"fits.csv").query("common")
table = d.pivot(index="star",columns="cut",values="cosine")[rank.cut]*100
n = len(table)-1
navy, teal, amber = "#24384e","#007973","#ba551b"
plt.rcParams.update({"font.size":11,"text.color":navy,"axes.labelcolor":navy,
                     "xtick.color":navy,"ytick.color":navy,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.spines.left":False})
fig,ax = plt.subplots(figsize=(9,5.1))
fig.subplots_adjust(left=.113,right=.97,bottom=.21,top=.75)
fig.text(.035,.917,"LHS 1817   /   How does its W2 projection rank as more pixels are vetoed?",
         weight="bold",fontsize=14)
fig.text(.035,.84,"Catalog profile fits at the 2010 phase",fontsize=11)
fig.text(.53,.84,"●   LHS 1817",weight="bold",color=teal)
fig.text(.73,.84,f"●   {n} comparison stars",color="#67788a")
x = np.arange(5)
ax.axvspan(2.82,3.18,color="#fcf1e6",zorder=-2)
ax.axhline(0,color=navy,lw=1)
ax.grid(axis="y",color="#dce4e8")
ax.set_axisbelow(True)
for i,r in table.iloc[1:].iterrows():
    ax.plot(x,r,color="#627d98",lw=1,marker="o",ms=3,alpha=.36)
ax.plot(x,table.loc[0],color=teal,marker="o",ms=9,lw=3,mec="white",mew=1,zorder=3)
ax.set_xticks(x,["No veto","Nearest","1 pixel","1.5 pixels","2 pixels"])
ax.get_xticklabels()[3].set_color(amber)
ax.get_xticklabels()[3].set_weight("bold")
ax.set_xlim(-.3,4.3)
ax.set_ylabel("Projection (% of mean flux)")
ax.spines["bottom"].set_color("#9caebb")
ax.tick_params(length=0,pad=7)
for i,r in enumerate(rank.itertuples()):
    ax.text(i,-.18,f"{r.at_least} of {n}",transform=ax.get_xaxis_transform(),
            ha="center",va="top",color=amber if i==3 else navy,weight="bold")
fig.text(.035,.041,"Counts give the stars that matched or exceeded LHS 1817. All cuts use the same comparison set.",fontsize=10)
fig.savefig(ROOT/"rank.png",dpi=150)
