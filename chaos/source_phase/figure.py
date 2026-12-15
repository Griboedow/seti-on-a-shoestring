"""Observed narrow-peak angles and conditional response to partial polarization changes."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from intensity import HERE

BLUE = "#255290"
GREEN = "#007A68"
INK = "#143147"


def make():
    d = pd.read_csv(HERE/"angles.csv")
    f = pd.read_csv(HERE/"fractions.csv")
    t = pd.read_csv(HERE/"dilution.csv")
    t = t[(t.generator=="map")&t.informed].set_index("model").loc[
        ["full","half","quarter","tenth","local"]]
    fig,ax = plt.subplots(1,3,figsize=(13.,4.7),gridspec_kw={"width_ratios":[1.,1.,1.22]})
    fig.subplots_adjust(left=.065,bottom=.22,right=.977,top=.75,wspace=.34)
    fig.text(.028,.915,"A bright peak can hide a weakly controlled component",color=INK,weight="bold",size=17)
    fig.text(.028,.845,"FRB 20220912A    /    Two Nançay bursts    /    139 intensity peaks    /    16 µs samples",color=INK,size=11)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.spines[["left","bottom"]].set_color("#A8B6C2")
        a.tick_params(length=0,color=INK,labelcolor=INK,pad=6)
        a.grid(axis="y",color="#DEE7EC",linewidth=.75)
        a.set_axisbelow(True)
    for a,name,col in zip(ax[:2],("B1","B2"),(BLUE,GREEN)):
        q = d[d.burst==name]
        a.set(xlim=(-2.2,2.2),ylim=(-2.2,2.2),xticks=range(-2,3),yticks=range(-2,3),
              xlabel="Set A angle offset (°)")
        a.axhline(0,color="#718998",lw=.8)
        a.axvline(0,color="#718998",lw=.8)
        a.plot([-2,2],[-2,2],ls="--",lw=1,c="#8295A1")
        a.scatter(q.a,q.b,color=col,s=24,alpha=.84,linewidth=.3,edgecolors="white")
        a.set_title(f"{name}    •    {len(q)} measured peaks",size=11,color=col,weight="bold",loc="left",pad=10)
        a.text(.04,.04,f"Median excess {100*f[f.burst==name].f.median():.1f}%",transform=a.transAxes,
               color=INK,bbox=dict(facecolor="white",edgecolor="none",alpha=.85),size=9.6)
    ax[0].set_ylabel("Set B angle offset (°)")
    a = ax[2]
    a.set_title("Applied rotation up to 12°",size=11,color=INK,weight="bold",loc="left",pad=10)
    xx = np.arange(len(t))
    a.set(ylim=(0,114),yticks=[0,25,50,75,100],ylabel="Recovery (%)",xlabel="Fraction subject to rotation")
    a.set_xticks(xx,["100%","50%","25%","10%","Local"])
    a.bar(xx-.18,t.hits/t.n*100,.35,color=BLUE,label="Signs")
    a.bar(xx+.18,t.joint/t.trials*100,.35,color=GREEN,label="Both steps")
    for x,n in zip(xx,t.joint):
        a.text(x+.18,100*n/64+2,f"{n}/64",ha="center",color=GREEN,fontsize=8)
    a.legend(frameon=False,loc="lower center",bbox_to_anchor=(.5,-.4),ncol=2,fontsize=9.5)
    fig.text(.028,.043,"Left and center show observed offsets from nearby emission. Right shows simulated rotations with known fractions.",
             size=9.3,color=INK)
    fig.savefig(HERE/"peaks.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    make()
