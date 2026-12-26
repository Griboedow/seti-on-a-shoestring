"""Illustrate the reversed quadrature and one ordinary surface construction."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

INK,BLUE,RED,GOLD,GREEN = "#162c43","#2e61a2","#ba422b","#ce7c18","#007b6b"
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.labelcolor":INK,
                     "xtick.color":INK,"ytick.color":INK,"font.size":10.2,
                     "axes.spines.right":False,"axes.spines.top":False,
                     "axes.edgecolor":"#89a0ae","axes.titleweight":"bold","axes.titlecolor":INK})
vis=pd.read_csv("quadratures.csv").query('case=="main" and channel=="along"')
orbit=pd.read_csv("astrometry.csv").query('channel=="along"')
fig,axes=plt.subplots(1,2,figsize=(11.4,5.3),gridspec_kw={"width_ratios":[1.25,1]})
fig.subplots_adjust(left=.077,right=.96,bottom=.22,top=.75,wspace=.31)
fig.text(.059,.911,"LHS 1817   /   One fixed position misses the optical wave",size=16.5,weight="bold")
fig.text(.06,.851,"The position signal changes sign when the first cosine changes sign. It points opposite to the simple cool-spot prediction.")
i=np.arange(5)
ax=axes[0]
ax.set_title("Moment out of phase with brightness",loc="left",pad=10)
ax.axhline(0,color=INK,lw=1.1)
ax.axvspan(-.5,1.5,color="#f1f5f8",zorder=0)
ax.grid(axis="y",color="#dce8ee",lw=.8)
ax.errorbar(i,vis.H*1000,yerr=np.stack((vis.H-vis.low99,vis.high99-vis.H))*1000,
            ls="",color=BLUE,marker="o",capsize=3.5,ms=7,lw=1.4,label="Measured, 99% block interval")
ax.scatter(i+.108,orbit.orbit_H*1000,s=62,marker="s",c=GOLD,edgecolor="white",zorder=4,label="From sky motion")
ax.text(.5,35,"C > 0",ha="center",weight="bold",color=BLUE)
ax.text(2.5,35,"C < 0",ha="center",weight="bold",color=BLUE)
ax.set_xticks(i,vis.sector)
ax.set_xlim(-.5,4.5)
ax.set_ylim(-14,42)
ax.set_yticks([-10,0,10,20,30,40])
ax.set_ylabel("H (thousandths of a pixel)")
ax.set_xlabel("TESS sector")
a=axes[1]
a.set_title("Two cool temperatures can fit",loc="left",pad=10)
a.grid(axis="y",color="#dce8ee",lw=.8)
a.set_axisbelow(True)
s=pd.read_csv("common.csv").query('mode=="spotted"')
for j,(temp,group) in enumerate(s.groupby("flare")):
    row=group.iloc[0]
    a.bar(j,row.cover2600*100,color=BLUE,width=.46)
    a.bar(j,row.cover3000*100,bottom=row.cover2600*100,color=GREEN,width=.46)
    a.text(j,row.cover2600*50,"2,600 K",va="center",ha="center",color="white",size=10)
    a.text(j,(row.cover2600+row.cover3000*.5)*100,"3,000 K",va="center",ha="center",color="white",size=10)
    a.text(j,row.mean_cover*100+1,f"{row.mean_cover:.1%}",ha="center",va="bottom",weight="bold")
a.set_ylabel("Mean covered area (%)")
a.set_xlabel("Assumed flare spectrum")
a.set_xticks([0,1],["8,000 K","12,000 K"])
a.set_ylim(0,51)
a.set_xlim(-.5,1.5)
fig.legend(*ax.get_legend_handles_labels(),loc="lower center",ncol=2,frameon=False,
           bbox_to_anchor=(.293,.016),columnspacing=1.15,handletextpad=.5,fontsize=9.6)
fig.text(.777,.061,"One illustration, with no change in mean coverage.",ha="center",fontsize=9.6)
fig.savefig("quadrature.png",dpi=154)
