"""Show where the measured local Planck limits constrain the test emitters."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

INK,BLUE,RED,GOLD,GREEN = "#162c43","#2e61a2","#ba422b","#ce7c18","#007b6b"
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.labelcolor":INK,
                     "xtick.color":INK,"ytick.color":INK,"font.size":10.2,
                     "axes.spines.right":False,"axes.spines.top":False,
                     "axes.edgecolor":"#89a0ae","axes.titleweight":"bold","axes.titlecolor":INK})
d=pd.read_csv("map_fits.csv").query("control==0")
d["ratio"]=d.upper_Jy/d.floor3
pairs=d.pivot(index="name",columns="GHz",values="ratio")
keep=d.groupby("name").flag3.all()
miss=(pairs.max(axis=1)<1)&~keep
fig,axes=plt.subplots(1,2,figsize=(11.4,5.25),gridspec_kw={"width_ratios":[1.25,1]})
fig.subplots_adjust(left=.085,right=.97,bottom=.228,top=.744,wspace=.39)
fig.text(.06,.918,"Could cold thermal emission supply part of the radio light?",size=16,weight="bold")
fig.text(.06,.853,"A grey 5–28 K source has a minimum submillimetre flux. Both Planck bands must be sensitive enough to test it.")
ax=axes[0]
ax.set_title("50 stars   /   upper envelope ÷ forecast",loc="left",pad=10)
ax.set(xscale="log",yscale="log",xlim=(.036,7),ylim=(.105,37))
ax.add_patch(Rectangle((.02,.08),.98,.92,color="#e1f3eb",zorder=0))
ax.axvline(1,lw=1,color=INK,ls="--")
ax.axhline(1,lw=1,color=INK,ls="--")
ax.set_xticks([.05,.1,.25,.5,1,2,5],["0.05","0.1","0.25","0.5","1","2","5"])
ax.set_yticks([.2,.5,1,2,5,10,20],[.2,.5,1,2,5,10,20])
ax.minorticks_off()
ax.set_xlabel("353 GHz")
ax.set_ylabel("545 GHz")
for group,clr,title,mark in [(keep,GREEN,"Below both, recovery ≥95%","o"),
                             (miss,GOLD,"Low recovery","D"),
                             (~(keep|miss),"#778ba1","Insufficient depth","o")]:
    ax.scatter(pairs.loc[group,353],pairs.loc[group,545],c=clr,label=title,s=47,
               edgecolor="white",lw=.8,marker=mark,zorder=3)
u=pairs.loc["G 249-36"]
ax.scatter(*u,c=RED,edgecolor="white",marker="*",s=195,zorder=4)
ax.annotate("LHS 1817",xy=u.values,xytext=(.11,4.7),color=RED,fontsize=10,
            arrowprops=dict(arrowstyle="-",lw=1,color=RED))
fig.legend(*ax.get_legend_handles_labels(),loc="lower center",ncol=3,frameon=False,
           bbox_to_anchor=(.293,.016),columnspacing=.7,handletextpad=.22,fontsize=9)
a=axes[1]
a.set_title("LHS 1817   /   0.50 mJy at 3 GHz",loc="left",pad=10)
f=pd.read_csv("secondary.csv").query("name=='G 249-36'").set_index(["mode","GHz"])
labels=["Upper envelope","Total forecast","Fitted forecast"]
a.set_xlim(0,5.15)
a.set_ylim(-.5,2.52)
for off,b,col in [(.15,353,BLUE),(-.15,545,RED)]:
    vals=[f.loc[("integrated",b),"upper_Jy"],f.loc[("integrated",b),"floor3"],f.loc[("fitted",b),"floor3"]]
    y=np.array([2,1,0])+off
    a.barh(y,vals,height=.246,color=col,label=f"{b} GHz")
    for x,row in zip(vals,y):
        a.text(x+.06,row,f"{x:.2f}",fontsize=9,va="center")
a.set_yticks([2,1,0],labels)
a.set_xlabel("Planck flux density (Jy), with bandpass")
a.set_xticks([0,1,2,3,4,5])
a.grid(axis="x",lw=.8,color="#e0e9ee")
a.set_axisbelow(True)
fig.legend(*a.get_legend_handles_labels(),loc="lower center",ncol=2,frameon=False,
           bbox_to_anchor=(.807,.016),columnspacing=1.5,handletextpad=.5,fontsize=9.7)
fig.savefig("brightness.png",dpi=154)
