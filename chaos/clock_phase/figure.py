"""Paired acquisition, independent transfer and width-selection controls."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent


def draw():
    s = pd.read_csv(HERE/"sensitivity.csv")
    v = pd.read_csv(HERE/"measurements.csv")
    a = pd.read_csv(HERE/"reacquired.csv")
    plt.rcParams.update({"font.size":10, "text.color":"#173044", "axes.labelcolor":"#173044",
                         "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#bec9d0"})
    fig,(l,r) = plt.subplots(1,2,figsize=(11.4,4.6),layout="constrained")
    fig.get_layout_engine().set(w_pad=.18,h_pad=.16,wspace=.07)
    for ax in (l,r):
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e1e9ed",lw=.8)
    m = s[s.kind=="map"]
    x = np.arange(len(m))
    for j,key,c,label in [(0,"old_lock","#9baeb9","Original"),(1,"new_lock","#137678","Choose phase"),
                          (2,"final_lock","#d06938","Also reject gain and timers")]:
        rects = l.bar(x+.27*(j-1),m[key],color=c,width=.24,label=label)
        l.bar_label(rects,fontsize=9,padding=2)
    l.set(xticks=x,xticklabels=["±15°","±30°","±60°","±90°"],ylim=(0,82),
          xlabel="Simulated differential phase",ylabel="Correct clocks out of 64 trials")
    l.set_title("The half-cell correction helps",loc="left",pad=12,weight="bold")
    l.legend(loc="upper left",framealpha=1,edgecolor="none",fontsize=9)
    r.axhline(.08,ls="--",color="#657684",lw=1)
    r.axhline(0,color="#aec2c9",lw=1)
    for k,color,sign in (("A","#137678",-1),("B","#d06938",1)):
        z = v[v.scan==k]
        x = np.arange(3)+sign*.045
        r.plot(x,z.edge,marker="o",color=color,lw=2,markeredgecolor="white",ms=9,label="Scan "+k)
        r.scatter(x,z.control,s=43,marker="x",c=color,lw=1.5)
    r.text(1.05,.085,"Required contrast",color="#52677a",fontsize=9)
    r.set(xticks=[0,1,2],xticklabels=["Acquisition","Near","Late"],ylim=(-.032,.154),
          xlabel="2017 observations  ·  crosses show the largest control",ylabel="Edge contrast")
    r.set_title("The sky fit fails on later samples",loc="left",pad=12,weight="bold")
    r.legend(loc="upper right",framealpha=1,edgecolor="none",fontsize=9,ncol=2)
    n = (a.width==64).sum()
    assert n==772 and len(a)==798
    fig.savefig(HERE/"phase.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    draw()
