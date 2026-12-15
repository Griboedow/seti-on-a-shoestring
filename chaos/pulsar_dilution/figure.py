"""Display fixed-grid sensitivity and why the short-repeat check has limited scope."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def draw():
    q = json.loads((HERE/"summary.json").read_bytes())
    with (HERE/"metrics.csv").open() as fp:
        rows = {(r["model"],r["group"]):r for r in csv.DictReader(fp)
                if r["method"]=="centered" and float(r["f"])==.5}
    fig,(left,right) = plt.subplots(1,2,figsize=(11.9,4.95),gridspec_kw={"width_ratios":[1.45,1]})
    fig.subplots_adjust(left=.151,right=.972,top=.715,bottom=.233,wspace=.265)
    ink,muted,rule = "#123043","#415a6c","#dce4e8"
    fig.text(.028,.91,"How much of the polarized signal needs to turn?",size=17.4,weight="bold",color=ink)
    fig.text(.028,.826,"Vela    /    Parkes, April 2019    /    52 new rotations    /    Known 16 µs grid, unknown labels",size=10.6,color=muted)
    left.set_title("Passes in both groups out of 24",color=ink,weight="bold",size=11.2,pad=13)
    matrix = np.array([q[k] for k in ("uncentered","centered","measured_blank")])
    for i,j in np.ndindex(matrix.shape):
        v = matrix[i,j]
        color = "#006c68" if v==24 else "#b85a1a" if v else "#edf1f3"
        left.add_patch(plt.Rectangle((j-.48,i-.475),.96,.95,color=color,ec="none"))
        left.text(j,i,str(v),va="center",ha="center",color="white" if v else muted,weight="bold",size=12)
    left.set_xlim(-.5,6.5)
    left.set_ylim(2.5,-.5)
    left.set_xticks(np.arange(7),["10%","20%","25%","⅓","40%","50%","75%"])
    left.set_yticks(range(3),["Without subtraction","After subtraction","Model + blank\nwith subtraction"])
    left.set_xlabel("Rotated fraction of the modeled component",labelpad=9,color=muted)
    left.spines[:].set_visible(False)
    right.set_title("Repeat strength at half contribution",color=ink,weight="bold",size=11.2,pad=13)
    labels = ["message","cycle5","cycle6","cycle10","cycle31"]
    right.axhline(.2,color="#9b581f",lw=1,ls="--",zorder=1)
    for k,color,marker,delta in [("A","#08766f","o",-.08),("B","#c05716","s",.08)]:
        v = [float(rows[name,k]["short"]) for name in labels]
        right.scatter(np.arange(5)+delta,v,color=color,marker=marker,s=47,zorder=3,label=k)
    right.set_xticks(np.arange(5),["Fresh","5","6","10","31"])
    right.set_ylim(0,.84)
    right.set_yticks([0,.2,.4,.6,.8])
    right.set_xlim(-.55,4.55)
    right.legend(ncol=2,frameon=False,loc="upper right",labelcolor=muted,columnspacing=1,handletextpad=.1)
    right.set_xlabel("Fractional trajectory period in ticks",labelpad=9,color=muted)
    right.spines[["top","right","left"]].set_visible(False)
    right.spines["bottom"].set_color(rule)
    right.grid(axis="y",lw=.8,color=rule)
    right.set_axisbelow(True)
    for ax in (left,right):
        ax.tick_params(length=0,pad=6,colors=muted,labelsize=9.6)
    fig.text(.028,.053,"The receiver checks lags 1–10. Median peak correlation stays below the 0.20 limit for fresh trajectories and the 31-tick cycle.",
             color=muted,size=9.7)
    fig.savefig(HERE/"sensitivity.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    draw()
