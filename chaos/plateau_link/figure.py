"""Show packet exposure and resolve the crossing in an inset panel."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from trains import HERE,limit,theory

d=json.loads((HERE/"scores.json").read_bytes())
blue="#243f58"
green="#007664"
orange="#b34112"
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"text.color":blue,
                     "axes.labelcolor":blue,"axes.edgecolor":"#b3c2cc","xtick.color":blue,"ytick.color":blue})
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.2,4.7),gridspec_kw={"width_ratios":[1.45,1]})
fig.subplots_adjust(left=.079,right=.965,top=.75,bottom=.215,wspace=.26)
fig.text(.078,.91,"A stable phase slope changes which receiver wins",fontsize=16,weight="bold")
fig.text(.078,.842,"One weak phase step per bit   /   three readings per packet   /   independent Gaussian read noise",fontsize=11)
n=np.arange(1,257)
p=np.array([theory(int(k))["guarantee"] for k in n])
for a in (ax,bx):
    a.grid(axis="y",color="#e2e8eb")
    a.tick_params(length=0,pad=6)
    a.set_axisbelow(True)
    a.set_xlabel("Packets sharing a phase slope",labelpad=7)
    a.axhline(100*limit(),lw=1.6,color=orange,ls="--")
    a.plot(n,100*p,lw=2.3,color=green)
ax.set_xscale("log",base=2)
ax.set_xticks([1,2,4,8,16,32,64,128,256],[str(2**j) for j in range(9)])
ax.set_xlim(.91,283)
ax.set_ylim(84.6,100.3)
ax.set_yticks([86,89,92,95,98,100])
ax.set_ylabel("Correct per scheduled sign (%)")
ax.axhline(100*d["doubler_local"],lw=1.4,color=blue,ls=":")
ax.text(60,97.3,"Local doubler",color=blue,ha="center")
ax.text(1.3,96,"Pooled passive",color=green)
ax.scatter([r["n"] for r in d["trains"]],[100*r["pooled"]/r["bits"] for r in d["trains"]],s=22,
           color="white",edgecolor=green,zorder=3)
bx.set_xlim(39.5,56.5)
bx.set_ylim(98.835,98.981)
bx.set_xticks([40,44,48,52,56])
bx.set_yticks([98.84,98.88,98.92,98.96])
bx.yaxis.set_major_formatter("{x:.2f}")
bx.text(40,98.928,"Any doubler decoder",color=orange)
bx.plot([48],[100*p[47]],"o",color=green,zorder=4)
bx.annotate("48 packets",xy=(48,100*p[47]),xytext=(50,98.87),arrowprops={"arrowstyle":"->","color":blue},color=blue)
ax.set_title("A   Full train",loc="left",weight="bold",fontsize=11)
bx.set_title("B   Near the analytic bound",loc="left",weight="bold",fontsize=11)
fig.text(.078,.033,"Open circles show simulations. The crossing uses analytic bounds for an unknown continuous seed and a fixed negative doubler.",fontsize=9)
fig.savefig(HERE/"train.png",dpi=180,facecolor="white")
