"""Replot target measurements using the small checked-in tables."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
d = pd.read_csv(HERE/"target.csv")
z = d[d.limit==.07]
quiet = d[d.limit==0]
w1, w2, ink = "#b45322", "#037e76", "#172f49"
plt.rcParams.update({"font.size":10, "axes.spines.top":False, "axes.spines.right":False})
fig = plt.figure(figsize=(11,4.7))
grid = fig.add_gridspec(2,2,width_ratios=[2.5,1.15],height_ratios=[2.4,1],wspace=.33,hspace=.22)
a = fig.add_subplot(grid[0,0])
b = fig.add_subplot(grid[1,0],sharex=a)
c = fig.add_subplot(grid[:,1])
a.axhline(0,color="#7e8d96",lw=1)
a.vlines(z.visit,z.w1*100,z.w2*100,color="#b8c5cc",linewidth=1.6)
for k,col,label,marker in [("w1",w1,"3.4 µm","o"),("w2",w2,"4.6 µm","s")]:
    a.scatter(z.visit,z[k]*100,color=col,s=28,label=label,marker=marker,zorder=4)
a.set(ylabel="Projection at old peak (%)",ylim=(-1.8,2.4))
a.tick_params(labelbottom=False)
a.legend(loc="lower center",ncol=2,frameon=False)
a.set_title("Paired scans at LHS 1817",loc="left",color=ink,pad=10)
b.bar(z.visit,100*z.sat/z.frames,color="#718699",width=.78)
b.scatter(quiet.visit,np.repeat(103,len(quiet)),marker="v",c=ink,s=40)
b.set(xticks=range(2,23,2),xlim=(1.35,22.65),ylim=(0,120),yticks=[0,50,100],
      xlabel="NEOWISE visit, 2014–2024",ylabel="Saturated W1\nframes (%)")
cells=2*(z.visit>=12).astype(int)+z.visit%2
for i,(k,col) in enumerate([("w1",w1),("w2",w2)]):
    c.barh(np.arange(4)+.33*(i-.5),100*z.groupby(cells)[k].mean(),height=.29,color=col)
c.set(yticks=np.arange(4),yticklabels=["Early even","Early odd","Late even","Late odd"],
      xlabel="Mean projection (%)",xlim=(0,1.05))
c.invert_yaxis()
c.set_title("Four groups of visits",loc="left",color=ink,pad=10)
fig.subplots_adjust(left=.085,right=.98,bottom=.22,top=.89)
fig.text(.53,.04,"Triangles mark visits still usable when all partially saturated frames are removed.",
         ha="center",color=ink)
fig.savefig(HERE/"color.png",dpi=150)
