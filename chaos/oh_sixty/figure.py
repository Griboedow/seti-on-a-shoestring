"""Plot the original lag search and the locked follow-up on other raw sections."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from blocks import ROOT
from windows import capture, series
from test_lag import values, lag_list


def plot():
    old, _ = series(capture())
    fresh = pd.read_csv(ROOT / "visits.csv").query("track=='line'")
    score = pd.read_csv(ROOT / "heldout.csv").query("track=='line'").iloc[0]
    ink, gray = "#172B43", "#526779"
    blue, coral = "#076F88", "#BA4A33"
    plt.rcParams.update({"font.family":"DejaVu Sans", "axes.labelcolor":ink, "text.color":ink,
                         "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#9AABB5",
                         "ytick.color":gray, "xtick.color":gray, "font.size":10})
    fig, (a, b) = plt.subplots(1,2,figsize=(11.4,4.0), gridspec_kw={"width_ratios":[1.1,1.]})
    fig.subplots_adjust(left=.067, right=.985, bottom=.19, top=.79, wspace=.28)
    fig.text(.028,.924,"W3(OH)    /    Testing the 2.684 s repeat",fontsize=16,fontweight="bold")
    a.set_title("Two maxima among 113 trial delays",loc="left",fontsize=12,pad=12)
    b.set_title("Nine unused sections at delay 60",loc="left",fontsize=12,pad=12)
    for ax in (a,b):
        ax.grid(axis="y",color="#E2E9ED",lw=.8)
        ax.set_axisbelow(True)
        ax.axhline(0,color="#98A8B5",lw=.8)
    a.axvline(60,color="#839BAE",ls="--",lw=1.)
    for s, color in zip("BC",(blue,coral)):
        y = old[s][:,0].T.imag > 0
        lags = lag_list(y.shape[-1])
        curve = values(y.astype(float)).min(axis=0)
        a.plot(lags,curve,color=color,lw=1.1,alpha=.86,label=f"Original {s}")
        a.scatter(60,curve[lags==60],s=45,color=color,edgecolor="white",zorder=4)
    a.set(xlim=(15,129),xticks=[16,40,60,80,104,128],xlabel="Lag in 44.739 ms slots",
          ylabel="Weaker weighted score")
    a.set_ylim(top=2.15)
    a.legend(frameon=False, loc="upper right", fontsize=9, handlelength=1.3, labelspacing=.24)
    pos = np.arange(len(fresh))
    for k,color,shape,shift in [("r0",blue,"o",-.1),("r1",coral,"s",.1)]:
        b.scatter(pos+shift,fresh[k],color=color,s=32,marker=shape,label=f"Bin set {int(k[1])+1}")
        b.scatter(9.45+shift,score[k],color=color,s=48,marker=shape)
    b.axvline(8.7,color="#BAC8D2",lw=.8)
    b.axhline(.1,color=gray,lw=1,ls="--")
    b.set_xticks([*pos,9.45],[*fresh.seq.astype(str),"Mean"])
    b.set(xlim=(-.55,10.05),ylim=(-.15,.172),xlabel="File number",ylabel="Lag-60 correlation")
    b.legend(loc="upper left",ncols=2,frameon=False,fontsize=9,handletextpad=.1,columnspacing=1.1)
    b.text(9.94,.108,"Required mean",ha="right",color=gray,fontsize=8)
    fig.savefig(ROOT / "sixty.png",dpi=145,facecolor="white")


if __name__ == "__main__":
    plot()
