"""Visualize the two largest direct episodes and the mask diagnostic."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
BLUE = "#124b72"
ORANGE = "#c55319"
TEAL = "#00796e"
DARK = "#172f3d"
GRAY = "#647b8b"
GAP = "#dfe6ea"
LAMP = "#ffe4ae"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.edgecolor":"#b3c2ca","text.color":DARK,
                     "axes.labelcolor":DARK,"xtick.color":DARK,"ytick.color":DARK,
                     "axes.titleweight":"bold","axes.titlesize":12,"legend.frameon":False})


def plot():
    data = pd.read_csv(ROOT/"k27_profiles.csv")
    shoulders = pd.read_csv(ROOT/"k27_shoulders.csv").query('not in_contrast')
    reductions = pd.read_csv(ROOT/"k27_reductions.csv").query('split=="late" and excluded=="none"')
    fig,ax = plt.subplots(3,2,figsize=(13.4,11.1),gridspec_kw={"height_ratios":[1.,.80,1.05]})
    fig.subplots_adjust(left=.087,bottom=.092,right=.965,top=.855,wspace=.247,hspace=.50)
    fig.text(.028,.956,"Kepler-27  /  A gap can turn falling light into a peak",fontsize=19,weight="bold")
    fig.text(.029,.922,"The two largest direct contributions occur just after the mask around a Kepler-27 c transit.",color=GRAY,fontsize=11.2)
    handles = [Line2D([],[],color=DARK,ls="none",marker="o",ms=5,label="PDC-SAP"),
               Line2D([],[],color=ORANGE,lw=2,label="49-point median"),
               Line2D([],[],color=TEAL,lw=2,label="Smooth fit excluding all test samples"),
               Patch(facecolor=GAP,label="Transit mask"),Patch(facecolor=LAMP,label="Predicted window")]
    fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.51,.914),ncol=5,fontsize=10.4,columnspacing=1.5)
    for i,qn in enumerate((10,15)):
        d = data[data.quarter==qn]
        w = d[d.weight>0]
        for j in (0,1):
            a = ax[j,i]
            a.axvspan(-5.6664,5.6664,color=GAP,lw=0)
            a.axvspan(w.hours.min()-.245,w.hours.max()+.245,color=LAMP,lw=0)
            a.set_xlim(-24,24)
            a.set_xticks(np.arange(-24,25,6))
            a.grid(axis="y",color="#e8eef0",lw=.8)
            a.set_axisbelow(True)
        a = ax[0,i]
        a.set_title(f"Q{qn}   /   Catalogue transit at BKJD {d.t_c.iloc[0]:.3f}",loc="left",pad=9)
        a.plot(d.hours,d.model_ppm/1000,color=TEAL,lw=2.2)
        a.plot(d.hours,d.median_base_ppm.where(d.good)/1000,color=ORANGE,lw=2.4)
        a.scatter(d.hours,d.relative_ppm/1000,c=DARK,s=13,zorder=3)
        if i==0:
            a.set_ylabel("Relative light (parts per thousand)")
        a = ax[1,i]
        a.axhline(0,color=GRAY,lw=.9)
        a.scatter(d.hours,d.median_residual,color=ORANGE,s=18,label="Median residual")
        a.scatter(d.hours,d.local_line_residual,color=BLUE,marker="x",s=20,label="Local line residual")
        a.set_ylim(-5.5,5.5)
        a.set_xlabel("Hours from catalogue transit")
        if i==0:
            a.set_ylabel("Residual / quarter scatter")
            a.legend(loc="lower right",fontsize=9,ncol=2,columnspacing=.8,handletextpad=.1)
    a = ax[2,0]
    a.set_title("51 comparison intervals around other masks",loc="left",pad=10)
    for col,name,color,marker in [("median_residual","Median",ORANGE,"o"),("line_residual","Local line",BLUE,"x")]:
        rho = shoulders.linear_prediction.corr(shoulders[col],method="spearman")
        a.scatter(shoulders.linear_prediction,shoulders[col],color=color,s=26,marker=marker,
                  alpha=.82,label=f"{name}   ρ = {rho:+.2f}")
    a.set_xlabel("Predicted bias from slope and missing times (scatter units)")
    a.set_ylabel("Mean residual (scatter units)")
    a.axhline(0,color=GRAY,lw=.9,zorder=0)
    a.legend(loc="upper left",fontsize=9.4)
    a = ax[2,1]
    a.set_title("Alternative baselines retain injected light",loc="left",pad=10)
    methods = ["median","local_line","bridged_median"]
    order = np.arange(3)
    for shift,amp,color,title in [(-.17,0,BLUE,"Observed"),(.17,1000,TEAL,"Add 1,000 ppm")]:
        scores = reductions[reductions.ppm==amp].set_index("method").loc[methods,"score"]
        bars = a.bar(order+shift,scores,width=.32,color=color,label=title)
        a.bar_label(bars,fmt="%.1f",padding=3,fontsize=9.5)
    a.set(xticks=order,xticklabels=["Median","Local line","Bridged median"],ylabel="Late contrast score",ylim=(0,23))
    a.legend(loc="upper right",fontsize=9.8)
    fig.text(.03,.022,"Exploratory checks on the same cadences. The original prediction failed its coverage cuts in both halves. Scores use quarter-normalized flux.",fontsize=10,color=GRAY)
    fig.savefig(ROOT/"mask_effect.png",dpi=150,facecolor="white")


if __name__=="__main__":
    plot()
