"""Plot measured linear-polarization swings and matched two-step projections."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from study import HERE, phase_span, data, weights


def render():
    d = data()
    rows,series = phase_span(d["x"].astype(complex),weights(d))
    with (HERE/"replay.csv").open() as fp:
        table = {(r["method"],r["group"]):r for r in csv.DictReader(fp) if r["track"]=="full"}
    colors = {"train":"#4e5864","A":"#02796e","B":"#bf531e"}
    ink,secondary,grid = "#173044","#425b6a","#dce4e8"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.2,
                         "axes.labelcolor":ink,"xtick.color":secondary,"ytick.color":secondary})
    fig,(left,right) = plt.subplots(1,2,figsize=(11.5,5.1),gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.085,right=.97,top=.72,bottom=.235,wspace=.31)
    fig.text(.028,.91,"A turning polarization reference on Vela",color=ink,weight="bold",fontsize=17.4)
    fig.text(.028,.838,"Parkes UWL    /    8 April 2019    /    16 µs cells    /    Two disjoint sets of 1 MHz channels",
             color=secondary,fontsize=10.4)
    for ax in (left,right):
        ax.spines[["top","right","left"]].set_visible(False)
        ax.spines["bottom"].set_color(grid)
        ax.grid(axis="y",lw=.8,color=grid,zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=6)
    left.set_title("Relative position angle across the pulse",loc="left",weight="bold",fontsize=11.4,color=ink,pad=12)
    start,stop = min(r["first"] for r in rows),max(r["stop"] for r in rows)
    ticks = np.arange(start,stop)
    pivot = np.clip(224,start,stop-1)
    for label in ("train","A","B"):
        for j in (0,1):
            if label=="train":
                lo,hi = start,stop
            else:
                row = next(r for r in rows if r["group"]==label and r["side"]==j)
                lo,hi = row["first"],row["stop"]
            t = np.arange(lo,hi)
            z = series[label][1][j,lo:hi]
            rel = np.unwrap(z-series["train"][1][j,pivot])
            rel -= 2*np.pi*np.rint(rel[np.clip(pivot-lo,0,len(t)-1)]/(2*np.pi))
            left.plot((t-224)*.016,np.rad2deg(rel)/2,ls="--" if j else "-",lw=1.6 if j else 2.0,
                      color=colors[label],alpha=.85,label=None if j else label.title())
    left.set_ylabel("Relative angle (degrees)")
    left.set_xlabel("Time from the pilot peak (ms)",labelpad=7)
    left.legend(ncol=3,loc="best",frameon=False,fontsize=9.7,handlelength=1.5,columnspacing=1.3)
    right.set_title("Two-step projection in later rotations",loc="left",weight="bold",fontsize=11.4,color=ink,pad=12)
    methods = ["static","affine","longitude"]
    b = np.array([[float(table[m,k]["two"]) for m in methods] for k in ("A","B")])
    right.axhline(.18,color="#86633f",ls="--",lw=1.1,zorder=1)
    right.axhline(0,color=ink,lw=.8,zorder=1)
    for j,k in enumerate(("A","B")):
        pos = np.arange(3)+.19*(2*j-1)
        right.bar(pos,b[j],width=.33,color=colors[k],zorder=3)
        for t,h in zip(pos,b[j]):
            right.text(t,h+(.04 if h>=0 else -.04),f"{h:.2f}",color=colors[k],ha="center",
                       va="bottom" if h>=0 else "top",fontsize=9.7,weight="bold")
    right.set_ylim(min(-.08,b.min()-.2),max(.4,b.max()+.18))
    right.set_xticks(np.arange(3),["Static","Local slope","Longitude"])
    fig.text(.028,.048,"Solid and dashed curves show alternate channels. The horizontal dashed line marks the +0.18 minimum. Other gates also apply.",
             fontsize=9.6,color=secondary)
    fig.savefig(HERE/"swing.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    render()
