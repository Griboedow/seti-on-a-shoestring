"""Plot two predeclared receiver questions on exactly the same late packets."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/name).open() as fp:
        return list(csv.DictReader(fp))


x = np.arange(5)
fig, (a,b) = plt.subplots(1,2,figsize=(11.6,4.2), layout="constrained",
                          gridspec_kw={"width_ratios":[1.1,1.]})
palette = ["#005da0","#b25013","#107468"]
rows = read("repeat_sensitivity.csv")
names = {"negative":"Negative doubling","passive":"Passive","reversal":"Four-read reversal"}
for (model,label),marker,col in zip(names.items(),["o","s","^"],palette):
    seq = []
    for k in (512,256,128,64,32):
        r = [z for z in rows if z["model"]==model and int(z["divisor"])==k]
        seq.append(100*sum(int(z["joint"]) for z in r)/sum(int(z["tests"]) for z in r))
    a.plot(x,seq,marker=marker,label=label,color=col,lw=2,ms=6,alpha=.94)
a.set_xticks(x, ["0.352","0.703","1.406","2.813","5.625"])
a.set(ylim=(64,103), yticks=[65,70,75,80,85,90,95,100],
      xlabel="Injected input in relative phase (degrees)",ylabel="Correct at both stations (%)")
a.set_title("Known response, 192 paired sign trials",loc="left",weight="bold",pad=12,fontsize=12)
a.legend(loc="lower right",frameon=False)
sky = read("repeat_sky.csv")
for j, site in enumerate(("jb","wb")):
    y = [-float(next(z for z in sky if z["stage"]==window and z["track"]=="line" and
             int(z["divisor"])==k)["shape_"+site]) for k in (512,32) for window in "DEF"]
    b.scatter(np.arange(6)+(j-.5)*.19, y,label=("Jodrell Bank","Westerbork")[j],
              color=palette[j],marker="os"[j],s=44,zorder=4)
b.axhline(.35,color="#425c70",ls="--",lw=1.3)
b.text(4.99,.375,"Required 0.35",ha="right",va="bottom",fontsize=10,color="#334c61")
b.axvline(2.5,color="#c3d1db",lw=1)
b.text(1,.72,"0.352° kick",ha="center",weight="bold",color="#203b52")
b.text(4,.72,"5.625° kick",ha="center",weight="bold",color="#203b52")
b.set(xlim=(-.5,5.5),ylim=(0,1.08),xticks=np.arange(6),xticklabels=list("DEFDEF"),
      ylabel="Concentration after a shared injection",xlabel="Later interval")
b.legend(loc="lower right",frameon=False,ncol=1)
b.set_title("Recognition requires both sites above the line",loc="left",weight="bold",pad=12,fontsize=12)
for ax in (a,b):
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#dce4ec",lw=.8)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#aebeca")
    ax.tick_params(colors="#294256")
    ax.title.set_color("#1d344c")
fig.savefig(HERE/"readout.png",dpi=150)
