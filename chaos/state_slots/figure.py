"""Visualize repeated engineering coverage and the cost of disagreeing schedules."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from slots import HERE


def draw():
    t = pd.concat([pd.read_csv(HERE/(s+".csv")).assign(stage=s) for s in "ABC"])
    q = t[t.groupby("TICID").covered.transform("all") & (t.stage != "A")].copy()
    baseline = q[["all_local","all_linear","even_local","even_linear"]].min(axis=1)
    q["gain"] = 100*(1-q.at_local/baseline)
    pair = q.pivot(index=["TICID","group"], columns="stage", values="gain").reset_index()
    r = pd.read_csv(HERE/"noise.csv")
    plt.rcParams.update({"font.size":10, "text.color":"#182f43", "axes.labelcolor":"#182f43",
                         "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#b3c2c8"})
    fig, (a,b) = plt.subplots(1,2, figsize=(11,4.7), layout="constrained")
    fig.get_layout_engine().set(w_pad=.18, h_pad=.14, wspace=.07)
    for ax in (a,b):
        ax.grid(axis="y", color="#e1e9ed", lw=.85)
        ax.set_axisbelow(True)
    for v in (0,20):
        for f in (a.axvline,a.axhline):
            f(v, color="#8b999f" if v==0 else "#bc6346", lw=1, ls="--")
    lo = min(-20,5*np.floor(q.gain.min()/5))
    a.set(xlim=(lo,24),ylim=(lo,24), xlabel="Visit B  ·  lower required attenuation",
          ylabel="Visit C  ·  lower required attenuation")
    a.fill_between([20,24],20,24, color="#f4ded2")
    for key,c,lab in (("active","#c75a2d","Flare sample"),("hosts","#147780","Planet hosts")):
        x = pair[pair.group==key]
        a.scatter(x.B,x.C, color=c, edgecolors="white", lw=.35, alpha=.77,
                  s=24, label=f"{lab} ({len(x)})")
    a.xaxis.set_major_formatter(PercentFormatter(100))
    a.yaxis.set_major_formatter(PercentFormatter(100))
    a.set_title("No star clears both 20% cuts", loc="left", weight="bold", pad=15)
    a.legend(loc="upper left", framealpha=1, edgecolor="none", fontsize=9)
    b.set_title("Small changes shift the sampling times", loc="left", weight="bold", pad=15)
    xx = np.arange(len(r))
    b.bar(xx, r.recall, width=.6, color="#96c6cb", label="Matched times")
    b.bar(xx, r.decoded, width=.35, color="#116973", label="Correct bits at matched times")
    b.set(ylim=(0,1.14), xticks=xx, xticklabels=["0","0.05","0.25","1"],
          xlabel="Added receiver noise / calibration scatter",
          ylabel="Fraction of 70,409 simulated transmissions")
    for i,y in enumerate(r.recall):
        b.text(i,y+.022, f"{100*y:.1f}%", ha="center", weight="bold")
    b.yaxis.set_major_formatter(PercentFormatter(1))
    b.legend(loc="upper right", frameon=False, fontsize=9)
    fig.savefig(HERE/"slots.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
