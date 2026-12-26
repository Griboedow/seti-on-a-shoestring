"""Signed flare measurements and detector predictions for the 12 eligible visits."""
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
rows=pd.read_csv("visits.csv")
main=rows.query("case=='main' and scale_ratio>=1.01 and events>0")
fig,axes=plt.subplots(1,2,figsize=(11.4,6.1),gridspec_kw={"width_ratios":[1.25,1]})
fig.subplots_adjust(left=.082,right=.959,bottom=.18,top=.778,wspace=.31)
fig.text(.059,.917,"The TESS camera predicts where the extra light appears",size=16.5,weight="bold")
fig.text(.06,.859,"For three other flare stars, the predicted direction missed by less than 13° in all 12 qualifying visits.")
a=axes[0]
a.set_title("Direction in detector coordinates",loc="left",pad=10)
a.plot([0,180],[0,180],color="#8293a5",ls="--",lw=1.2)
a.fill_between(np.arange(181),np.arange(181)-30,np.arange(181)+30,color="#edf3f7")
a.set_xlim(0,190)
a.set_ylim(0,190)
a.grid(color="#e0e9ee")
a.set_axisbelow(True)
a.set_xticks(np.arange(0,181,30))
a.set_yticks(np.arange(0,181,30))
a.set_ylabel("Measured angle (degrees)")
a.set_xlabel("Predicted angle (degrees)")
a=axes[1]
a.set_title("Error by star and sector",loc="left",pad=10)
a.set_ylim(-.6,11.65)
a.set_xlim(-33,33)
a.axvline(0,color=INK,lw=1)
a.axvspan(-30,30,color="#edf3f7")
a.grid(axis="x",color="#d8e3ea")
a.set_axisbelow(True)
a.set_xticks(np.arange(-30,31,15))
a.set_xlabel("Measured minus predicted (degrees)")
k=11
labels=[]
for name,display,mark,color in [("Proxima","Proxima Centauri","o",BLUE),
                                ("SCR J0740","SCR J0740−4257","D",RED),
                                ("AP Col","AP Col","^",GREEN)]:
    group=main.query("name==@name").sort_values("sector")
    theta=np.rad2deg(np.arctan2(group.axis_row,group.axis_col))
    axes[0].scatter(theta,theta+group.angle,color=color,s=76,marker=mark,
                    label=display,edgecolor="white",zorder=4)
    for r in group.itertuples():
        a.plot([0,r.angle],[k,k],lw=1.6,color=color,zorder=3)
        a.scatter(r.angle,k,s=68,marker=mark,c=color,edgecolor="white",zorder=4)
        delta=2.2*np.sign(r.angle)
        a.text(r.angle+delta,k,f"{r.angle:+.1f}°",va="center",ha="left" if delta>0 else "right",
               color=color,fontsize=9.6)
        k-=1
        labels.append(f"S{r.sector}")
    if k>0:
        a.axhline(k+.5,lw=1,color="white")
a.set_yticks(np.arange(11,-1,-1),labels)
fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",ncol=3,frameon=False,
           bbox_to_anchor=(.505,.025),columnspacing=2,handletextpad=.5,fontsize=10)
fig.savefig("angles.png",dpi=154)
