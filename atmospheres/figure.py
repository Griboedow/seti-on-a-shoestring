"""Plot the reduction sensitivity and the held-out NIRSpec predictions."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID = "#16283C", "#4A6073", "#DFE7ED"
TEAL, ORANGE = "#007D79", "#B85227"
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":11, "text.color":INK,
                     "axes.labelcolor":MUTED, "axes.edgecolor":GRID, "xtick.color":MUTED,
                     "ytick.color":MUTED, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.spines.left":False, "axes.axisbelow":True})
fig = plt.figure(figsize=(14.5, 7.5))
fig.text(.04,.925,"K2-18 b shows repeatable absorption near 3.3 μm", weight="bold", fontsize=22)
fig.text(.04,.87,"The more distinctive long-wave dimethyl sulfide feature is weak across all 13 versions of a single MIRI transit.",
         fontsize=12.4,color=MUTED)
fig.text(.04,.78,"One MIRI visit, different reductions",fontsize=15,weight="bold")
fig.text(.545,.78,"Two new NIRSpec visits",fontsize=15,weight="bold")
fig.text(.04,.735,"Dimethyl sulfide template by wavelength interval",color=MUTED)
fig.text(.545,.735,"Atmospheric predictions in new data, then residual DMS",color=MUTED)
left = fig.add_axes([.14,.229,.31,.438])
right = fig.add_axes([.687,.229,.263,.438])
fits = pd.read_csv("fits.csv")
results = fits.query("detector == 'MIRI' and mode == 'reference' and species == 'DMS'").pivot(
    index="pipeline", columns="region", values="z")
labels = ["JExoRES","JexoPipe","exoTEDRF","SPARTA","Eureka"] + [f"Shift{i}" for i in range(8)]
rows = results.loc[labels]
y = np.arange(len(labels))[::-1]
left.hlines(y, rows.blue, rows.red, color="#B5C4D0", lw=1.8)
left.scatter(rows.blue,y,s=54,color=TEAL,label="6.1–8.4 μm", zorder=4)
left.scatter(rows.red,y,s=49,marker="D",color=ORANGE,label="8.4–10.5 μm",zorder=4)
left.set_yticks(y,[k.replace("Shift","Pixel shift ").replace("Eureka","Eureka!") for k in labels],fontsize=10)
left.set_xlim(-1.7,3.05)
left.set_ylim(-.6,12.6)
left.set_xticks([-1,0,1,2,3])
for v in [7.5,10.5]:
    left.axhline(v,lw=.9,color=GRID)
held = pd.read_csv("held_out.csv").query("mode == 'physical'").set_index("pipeline")
transfer = pd.read_csv("atmosphere_transfer.csv").query("mode == 'reference'").set_index(["pipeline","band"])
right.set_xlim(-2.2,4.7)
right.set_ylim(-.65,3.65)
right.set_xticks([-2,-1,0,1,2,3,4])
right.set_yticks([3,2,1,0], ["3.3 μm region","4.3 μm region","2.3 μm region","DMS at 3.4 μm"])
right.axhline(.5,lw=1,color="#BCCBD5", ls="--")
for p,m,color,off in [("Eureka","o",TEAL,.115),("exoTEDRF","D",ORANGE,-.115)]:
    z = [transfer.loc[(p,k),"z"] for k in ["CH4_3.3","CO2_4.3","CH4_2.3"]] + [held.loc[p,"z"]]
    heights = np.array([3,2,1,0])+off
    right.hlines(heights,0,z,lw=2.2,color=color,alpha=.72)
    right.scatter(z,heights,s=62,marker=m,color=color,label=p.replace("Eureka","Eureka!"),zorder=4)
for ax in [left,right]:
    ax.grid(axis="x",color=GRID)
    ax.axvline(0,color="#7A8E9D",lw=1.2)
    ax.tick_params(which="both",length=0,pad=7)
    ax.set_xlabel("Fitted coefficient / standard error",labelpad=8)
    ax.legend(loc="upper center",bbox_to_anchor=(.50,-.196),ncol=2,frameon=False,
              columnspacing=1.4,handletextpad=.2)
fig.text(.04,.037,"Positive values favor absorption at the predicted wavelengths. The two pipelines share photons. The 2.3 μm check uses a separate pair of visits.",
         fontsize=10.4,color=MUTED)
fig.savefig("spectral_check.png",dpi=145)
