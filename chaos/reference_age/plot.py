"""Show stale and updated phase decisions on the very same held-out giant pulses."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def draw():
    d = pd.read_csv(HERE/"age.csv")
    plt.rcParams.update({"font.size":10, "text.color":"#173044", "axes.labelcolor":"#173044",
                         "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#bec9d0"})
    fig,axes = plt.subplots(1,2,figsize=(11.5,4.35),layout="constrained",sharey=True)
    fig.get_layout_engine().set(w_pad=.18,h_pad=.16,wspace=.07)
    for ax,(date,r) in zip(axes,d.groupby("mjd")):
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e1e9ed",lw=.8)
        ax.axhline(.5,ls="--",color="#8997a2",lw=1)
        x = np.arange(len(r))
        for key,color,label,delta in [("stale","#b8552c","Initial calibration",-.13),
                                      ("fresh","#11696c","Refreshed",.13)]:
            v = r[key].to_numpy()/np.maximum(1,r.n.to_numpy())
            ok = r.n.to_numpy()>=64
            for i,y in enumerate(v):
                if r.n.iloc[i]>0:
                    ax.vlines(i+delta,.5,y,color=color,lw=2.3)
                    ax.scatter(i+delta,y,s=44,facecolor=color if ok[i] else "white",
                               edgecolor=color,lw=1.6,label=label if i==0 else None,zorder=3)
        labels = [str(k).replace("-","–")+f"\n(n={n})" for k,n in zip(r.age_bin,r.n)]
        ax.set(ylim=(.25,1.04),xlim=(-.48,4.48),xticks=x,xticklabels=labels,
               xlabel="Seconds since the initial calibration ended")
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_title(f"B1937+21    /    MJD {date}",loc="left",weight="bold",pad=12)
        ax.legend(loc="lower left",framealpha=1,edgecolor="none",ncol=2,fontsize=9)
    axes[0].set_ylabel("Positive relative field projection")
    fig.savefig(HERE/"age.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    draw()
