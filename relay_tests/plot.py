"""Diagnostic figures for the early four-time Kepler sensitivity audit."""
import os
from geometry import ROOT,CACHE
os.environ.setdefault("MPLCONFIGDIR",str(CACHE/"runtime"/"mpl"))
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK,DIM,GRID = "#183245","#476577","#dce6eb"
BLUE,TEAL,GOLD,RED = "#2B689F","#007C70","#BD7927","#B74628"


def style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.2,
        "text.color":INK,"axes.labelcolor":INK,"axes.spines.right":False,
        "axes.spines.top":False,"axes.edgecolor":GRID,"axes.titleweight":"bold",
        "xtick.color":DIM,"ytick.color":DIM,"grid.color":GRID,"grid.linewidth":.75,
        "axes.axisbelow":True,"legend.frameon":False,"legend.fontsize":9})


def main():
    style()
    g = pd.read_csv(ROOT/"geometry.csv").query("eligible")
    det = pd.read_csv(ROOT/"periods.csv")
    ladder = pd.read_csv(ROOT/"quartiles.csv")
    s = pd.read_csv(ROOT/"sensitivity.csv").set_index("scenario")
    fig,ax = plt.subplots(2,2,figsize=(13.1,8.6))
    fig.subplots_adjust(left=.085,right=.97,top=.828,bottom=.115,wspace=.31,hspace=.50)
    fig.text(.054,.938,"When the four-time filter can erase a two-planet signal",size=19,weight="bold")
    fig.text(.054,.891,"Kepler Q0–8 masks and noise. The first row isolates geometry. The second row tests added light through the full filter.",size=11,color=DIM)
    a = ax[0,0]
    a.scatter(g.detuning,g.gain,s=10,color=TEAL,alpha=.38,edgecolor="none",label="Eligible directions")
    a.set_xscale("log")
    a.set(ylim=(-.055,1.34),xlabel="Distance to an integer period ratio (cycles)",ylabel="Geometric gain")
    a.grid(axis="y")
    a.axhline(1,lw=.9,ls="--",color=DIM)
    a.set_title("A   Natural period ratios in the survey",loc="left",pad=10)
    a.text(.03,.93,f"{len(g):,} directions with sufficient coverage",transform=a.transAxes,color=DIM,fontsize=9.6,va="top",bbox=dict(fc="white",ec="none",pad=1.5))
    a = ax[0,1]
    a.set_title("B   Change only the longer clock and orbital scale",loc="left",pad=10)
    i = np.arange(len(det))
    k = "nonzero_gain_"
    a.fill_between(i,det[k+"p16"],det[k+"p84"],alpha=.14,color=BLUE,label="16th to 84th percentile")
    a.plot(i,det[k+"median"],"o-",lw=2,color=BLUE,label="Median gain")
    a.set(ylim=(-.055,1.21),xticks=i,xticklabels=[f"{v:g}" for v in det.offset],
          xlabel="Added fraction of the inner period (cycles)",ylabel="Geometric gain")
    a.grid(axis="y")
    a.legend(loc="upper left")
    a = ax[1,0]
    a.set_title("C   Beam strength and sky background",loc="left",pad=10)
    for name,color,legend in [("low",TEAL,"Low background ratio"),("high",RED,"High background ratio")]:
        d = ladder[(ladder.axis=="background_ratio")&(ladder.quartile==name)&ladder.scenario.str.startswith("ppm_")].copy()
        d["x"] = d.scenario.str[4:].astype(int)
        d = d.sort_values("x")
        a.plot(d.x,100*d.fraction,"o-",ms=6,color=color,lw=2,label=legend)
    a.set_xscale("log")
    a.set(ylim=(-3,105),xticks=[30,100,300,1000],xticklabels=["30","100","300","1,000"],
          xlabel="Added light at full visibility (ppm)",ylabel="Passing the early cuts (%)")
    a.grid(axis="y")
    a.legend(loc="lower right")
    a = ax[1,1]
    a.set_title("D   Test one change at a time",loc="left",pad=10)
    cases = [("reference","Nominal 2° beam"),("light_time","Light travel time"),
             ("clock_30","30 min delay"),("node_+2","Node +2°"),("impact_flip","Impact sign flip"),
             ("angle_1","1° beam"),("duty","25% duty"),("reverse","Reverse link")]
    z = [100*s.loc[t,"fraction"] for t,_ in cases]
    colors = [TEAL]+[BLUE]*4+[GOLD]*2+[RED]
    a.barh(np.arange(len(z)),z,height=.54,color=colors)
    a.set(yticks=np.arange(len(z)),yticklabels=[label for _,label in cases],
          xlabel="Passing at the host-specific test strength (%)",xlim=(0,106))
    a.invert_yaxis()
    a.tick_params(axis="y",length=0,labelsize=9.5,pad=7)
    a.grid(axis="x")
    for j,u in enumerate(z):
        a.text(u+1.6,j,f"{u:.0f}%",va="center",fontsize=9.2)
    fig.text(.054,.025,"The test adds light to processed aperture photometry. A passing injection measures sensitivity, independent of the later validation.",color=DIM,fontsize=9.9)
    fig.savefig(ROOT/"sensitivity.png",dpi=154,facecolor="white")


if __name__=="__main__":
    main()
