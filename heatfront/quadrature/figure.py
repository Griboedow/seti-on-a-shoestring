"""Illustrate the reversed quadrature and the spectral dependence of spot coverage."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
fig.text(.06,.851,"A single blackbody spot plus velocity modulation predicts the opposite sign. Two cool temperatures can fit the wave.")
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
a.set_title("Mean area covered by cool regions",loc="left",pad=10)
a.grid(axis="x",color="#dce8ee",lw=.8)
a.set_axisbelow(True)
s=pd.read_csv("coverage.csv").query('populations==2 and reference_shift_nm==0')
xp=pd.read_csv("empirical.csv")
for j,fl in enumerate((8000,12000)):
    models=s.query("flare==@fl").set_index("atmosphere")
    empir=xp.query("flare==@fl").total
    offsets=[models.loc["Planck","inner"],models.loc["PHOENIX","inner"],empir.mean()]
    for idx,val in enumerate(offsets):
        y=2-idx+(.135 if j==0 else -.135)
        color=(BLUE,GREEN)[j]
        a.barh(y,val*100,height=.205,color=color,label=f"{fl:,} K flare" if idx==0 else None)
        tag=f"{val:.1%}" if idx!=2 else f"{100*empir.min():.1f}–{100*empir.max():.1f}%"
        a.text(val*100+1,y,tag,ha="left",va="center",color=INK,size=9)
a.set_yticks([2,1,0],["Planck","PHOENIX","Scaled to\nGaia"])
a.set_xlabel("Mean covered area (%)")
a.set_xticks(np.arange(0,51,10))
a.set_xlim(0,55)
a.set_ylim(-.5,2.5)
fig.legend(*ax.get_legend_handles_labels(),loc="lower center",ncol=2,frameon=False,
           bbox_to_anchor=(.293,.016),columnspacing=1.15,handletextpad=.5,fontsize=9.6)
fig.legend(*a.get_legend_handles_labels(),loc="lower center",ncol=2,frameon=False,
           bbox_to_anchor=(.777,.016),columnspacing=1.15,handletextpad=.5,fontsize=9.6)
fig.savefig("quadrature.png",dpi=154)
