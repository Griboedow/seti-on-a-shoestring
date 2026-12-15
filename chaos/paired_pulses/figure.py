"""Plot agreement, frame finding and gap localization from aggregate counts only."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from extract import ROOT


def main():
    navy, blue, red, grey = "#142F48","#006C85","#BF5026","#607381"
    plt.rcParams.update({"font.size":10.5,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#bac9d0","axes.labelcolor":navy,
                         "text.color":navy,"xtick.color":grey,"ytick.color":grey})
    fig = plt.figure(figsize=(11.5,6.6),layout="constrained")
    gs = fig.add_gridspec(2,2,hspace=.10,wspace=.07)
    a,b,c = fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,:])
    s = pd.read_csv(ROOT/"scores.csv")
    controls = pd.read_csv(ROOT/"controls.csv")
    lookup = pd.read_csv(ROOT/"lookup.csv")
    rec = pd.read_csv(ROOT/"recovery.csv")
    pos = pd.read_csv(ROOT/"positions.csv")
    for j,(method,label,col) in enumerate([("maximum","Brightest position",blue),
                                            ("median","Three median bits",red)]):
        cal = s[s.method==method]
        co = controls[controls.method==method]
        lo = lookup[(lookup.method==method) & ~lookup.other_section]
        r = rec[(rec.method==method) & (rec.target=="same")]
        z = pos[(pos.method==method) & ~pos.other].groupby("lost").sum(numeric_only=True)
        def aligned(x):
            return 100*x.same.sum()/x.n.sum()
        vals = [aligned(cal),aligned(co[co.control=="earlier"]),aligned(co[co.control=="later"])]
        p = np.arange(3)+.19*(2*j-1)
        bars = a.bar(p,vals,width=.36,color=col,label=label)
        a.bar_label(bars,fmt="%.1f",padding=2,fontsize=9)
        vals = [100*lo.correct.sum()/40]+[100*g.correct.sum()/g.frames.sum() for _,g in r.groupby("pulses")]
        bars = b.bar(p,vals,width=.36,color=col,label=label)
        b.bar_label(bars,fmt="%.1f",padding=2,fontsize=9)
        c.step(np.arange(128)+1,z.correct/z.trials*100,where="mid",color=col,label=label,lw=1.85)
    for ax in (a,b,c):
        ax.set_ylim(0,115)
        ax.set_yticks([0,25,50,75,100])
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e1e9ed",lw=.8)
    a.set_xticks(range(3),["Aligned","One earlier","One later"])
    b.set_xticks(range(3),["64, grid","64, all starts","128, all starts"])
    a.set_title("Agreement depends on the pulse count",loc="left",weight="bold")
    a.set_ylabel("Exact words (%)")
    a.legend(frameon=False,fontsize=9.5,loc="center right",bbox_to_anchor=(1,.72))
    b.set_title("Longer references identify the frame",loc="left",weight="bold")
    b.set_ylabel("Correct starts (%)")
    c.set_title("One unmarked loss is hardest to repair near a frame boundary",loc="left",weight="bold")
    c.axvspan(32.5,96.5,color="#e1e9ed",alpha=.7,zorder=-2)
    c.set_xticks([1,16,32,48,64,80,96,112,128])
    c.set(xlim=(1,128),xlabel="Position of pulse removed from a 128-pulse frame",
          ylabel="Correct starts (%)")
    c.legend(frameon=False,loc="lower center",ncol=2)
    fig.savefig(ROOT/"timing.png",dpi=165)


if __name__=="__main__":
    main()
