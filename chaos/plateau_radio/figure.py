"""Plot the measured costs of using one slope for a longer region."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from study import HERE,WIDTHS,BLOCKS

d=json.loads((HERE/"scores.json").read_bytes())
ink="#223c54"
green="#007664"
orange="#b34112"
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"text.color":ink,
                     "axes.labelcolor":ink,"axes.edgecolor":"#b3c2cc","xtick.color":ink,"ytick.color":ink})
fig,axes=plt.subplots(1,3,figsize=(11.5,4.85),sharey=True)
fig.subplots_adjust(left=.077,right=.975,top=.75,bottom=.235,wspace=.13)
fig.text(.077,.91,"A longer phase fit can help or hurt on the same downlink",fontsize=16,weight="bold")
fig.text(.077,.84,"Cassini   /   DSS-14 and DSS-25   /   512 seconds of measured disturbances   /   synthetic ±5.625° kicks",fontsize=11)
for a,w in zip(axes,(10,50,250),strict=True):
    r=d[str(w)]
    a.grid(axis="y",color="#e2e8eb")
    a.tick_params(length=0,pad=6)
    a.set_axisbelow(True)
    a.set_xscale("log",base=2)
    a.set_xlim(.8,170)
    a.set_xticks(BLOCKS,[str(k) for k in BLOCKS])
    a.set_ylim(43,104)
    a.set_yticks(range(50,101,10))
    a.set_title(f"{w} ms per slot",loc="left",fontsize=11,weight="bold")
    a.axhline(100*r["doubler"]["rate"],lw=1.6,color=orange,ls="--")
    a.plot(BLOCKS,[100*r["pooled"][str(k)]["rate"] for k in BLOCKS],lw=2.3,color=green,marker="o",ms=5)
    a.set_xlabel("Packets per fit",labelpad=7)
axes[0].set_ylabel("Both sites correct (%)")
axes[0].text(1.05,70,"Local doubler",color=orange)
axes[0].text(5.5,51.5,"Pooled passive",color=green)
axes[2].text(4,86,"4 s",ha="center",weight="bold",color=green)
axes[2].text(127,52,"128 s",ha="center",weight="bold",color=green)
fig.text(.077,.036,"Each panel uses the same recorded interval. Only three of four phase readings are used. The doubler reads each packet separately.",fontsize=9)
fig.savefig(HERE/"blocks.png",dpi=180,facecolor="white")
