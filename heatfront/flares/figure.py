"""Illustrate phase and camera-relative positions on the two discovery sectors."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

INK,BLUE,RED,GOLD,GREEN = "#162c43","#2e61a2","#ba422b","#d78322","#007b6b"
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.labelcolor":INK,
                     "xtick.color":INK,"ytick.color":INK,"font.size":10.2,
                     "axes.spines.right":False,"axes.spines.top":False,
                     "axes.edgecolor":"#89a0ae","axes.titleweight":"bold","axes.titlecolor":INK})
ev = pd.read_csv("events.csv").query("main")
axdata = pd.read_csv("axes.csv").query("corrected")
fig = plt.figure(figsize=(10.7,6.6))
grid = fig.add_gridspec(2,2,left=.09,right=.966,top=.76,bottom=.139,wspace=.18,hspace=.48,
                        height_ratios=(.82,1.8))
fig.text(.087,.925,"LHS 1817   /   Optical outbursts and the twice-per-orbit signal",
         fontsize=16,fontweight="bold")
fig.text(.088,.877,"The weaker outbursts repeat the displacement of the stronger ones. Its direction changes between detectors.")
for j,sec in enumerate((19,60)):
    d = axdata.query("sector==@sec").set_index("signal")
    a,b = fig.add_subplot(grid[0,j]),fig.add_subplot(grid[1,j])
    a.set_title(f"TESS sector {sec}    ·    camera 2, CCD {int(d.ccd.iloc[0])}",loc="left",pad=6)
    a.axvline(0,color=INK,lw=1,ls="--")
    a.set_yscale("log")
    a.set_xlim(-.5,.5)
    a.set_ylim(.75,55)
    a.set_yticks([1,5,20],[1,5,20])
    a.minorticks_off()
    a.set_xticks(np.arange(-.5,.51,.25))
    a.set_xlabel("Cycles from the 2010 infrared maximum",labelpad=3)
    for event in ev[ev.sector==sec].itertuples():
        color=RED if event.lower_rise>.05 else GREEN
        a.vlines(event.phase,.75,100*event.lower_rise,lw=1.5,color=color)
        a.scatter(event.phase,100*event.lower_rise,c=color,s=44,edgecolors="white",zorder=3)
    b.set_aspect("equal",adjustable="box")
    b.set_xlim(-.27,.28)
    b.set_ylim(-.085,.186)
    b.set_xticks([-.2,-.1,0,.1,.2])
    b.set_yticks([-.05,0,.05,.1,.15])
    b.set_xlabel("Column offset (pixels)")
    b.grid(color="#e0e9ee",lw=.8)
    b.set_axisbelow(True)
    u = d.iloc[0]
    x = np.array([-.27,.28])
    b.plot(x,x*u.axis_row/u.axis_col,color="#8698a2",lw=1.4,ls="--",zorder=2)
    b.scatter(0,0,c=INK,s=68,marker="s",zorder=5,edgecolor="white")
    for tag,marker,col in [("strong","o",RED),("weak","D",GREEN),("first","^",BLUE)]:
        row=d.loc[tag]
        b.scatter(row.col,row.row,c=col,s=92,marker=marker,zorder=5,edgecolor="white")
    if not j:
        a.set_ylabel("Rise (%)")
        b.set_ylabel("Row offset (pixels)")
items = [Line2D([],[],marker=m,linestyle="",color=c,label=l,markersize=7) for m,c,l in
         [("s",INK,"Double wave"),("^",BLUE,"Fundamental"),("o",RED,"Stronger outbursts"),("D",GREEN,"Weaker outbursts")]]
items.append(Line2D([],[],linestyle="--",color="#8698a2",label="Smaller plate scale"))
fig.legend(handles=items,frameon=False,ncol=5,loc="lower center",bbox_to_anchor=(.524,.022),
           columnspacing=1.1,handletextpad=.4,fontsize=9.6)
fig.savefig("centers.png",dpi=165)

# Camera-axis prediction. This panel uses only the three additional visits.
plt.close(fig)
held = pd.read_csv("later_axes.csv").query("corrected")
fig, panels = plt.subplots(1,3,figsize=(10.7,4.7))
fig.subplots_adjust(left=.077,right=.982,bottom=.22,top=.75,wspace=.10)
fig.text(.063,.91,"LHS 1817   /   The camera predicts the offset on three more visits",
         fontsize=15.4,fontweight="bold")
fig.text(.064,.845,"Each dashed line comes from the image scale alone. The shaded region spans the preselected ±20° tolerance.")
from matplotlib.patches import Wedge, Circle
for j,(sec,ax) in enumerate(zip((20,59,73),panels)):
    d = held.query("sector==@sec").set_index("signal")
    a,b = d.loc["first"],d.loc["pooled"]
    ax.set_title(f"Sector {sec}  ·  CCD {int(a.ccd)}  ·  miss {a.degrees:.1f}°",loc="left",pad=6,fontsize=10.4)
    theta = np.rad2deg(np.arctan2(a.axis_row,a.axis_col))
    for angle in (theta,theta+180):
        ax.add_patch(Wedge((0,0),.43,angle-20,angle+20,color="#e1eef4",zorder=0))
    ax.set_aspect("equal")
    ax.set_ylim(-.085,.224)
    ax.set_xlim((-.07,.295) if not j else (-.25,.115))
    ax.plot(np.array([-.38,.38])*a.axis_col,np.array([-.38,.38])*a.axis_row,
            color="#7a90a1",lw=1.4,ls="--",zorder=1)
    ax.set_axisbelow(True)
    ax.grid(color="#e0e9ee",lw=.8)
    ax.set_xlabel("Column offset (pixels)")
    ax.set_yticks([-.05,0,.05,.1,.15,.2])
    if not j:
        ax.set_ylabel("Row offset (pixels)")
    else:
        ax.tick_params(labelleft=False)
    ax.scatter(0,0,c=INK,s=68,marker="s",zorder=5,edgecolor="white")
    ax.add_patch(Circle((a.col,a.row),a.error95,facecolor="none",edgecolor=BLUE,zorder=3,lw=.8))
    ax.scatter(a.col,a.row,c=BLUE,s=74,marker="^",zorder=5,edgecolor="white")
    ax.scatter(b.col,b.row,c=RED,s=78,marker="o",zorder=5,edgecolor="white")
items = [Line2D([],[],marker=m,linestyle="",color=c,label=l,markersize=7) for m,c,l in
         [("s",INK,"Double wave"),("^",BLUE,"Fundamental"),("o",RED,"Outbursts together")]]
items.append(Line2D([],[],linestyle="--",color="#7a90a1",label="Smaller plate scale"))
fig.legend(handles=items,frameon=False,ncol=4,loc="lower center",bbox_to_anchor=(.515,.025),
           columnspacing=1.65,handletextpad=.45,fontsize=10)
fig.savefig("camera.png",dpi=165)
