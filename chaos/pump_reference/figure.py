"""Plot the frozen comparison without tuning the receiver on the measured trials."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from dynamics import HERE,LEVELS

d=json.loads((HERE/"scores.json").read_bytes())
ink="#19324b"
rust="#b74a26"
green="#007664"
plt.rcParams.update({"text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink,
                     "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#b3c2cc",
                     "font.size":10.5})
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.6,4.7))
fig.subplots_adjust(left=.075,right=.974,bottom=.206,top=.76,wspace=.16)
fig.text(.074,.92,"Which measurement is worth spending precision on?",weight="bold",fontsize=16)
fig.text(.074,.852,"Two-mode simulation   /   fixed input kick   /   shared budget of three measurement units",fontsize=11)
for a in (ax,bx):
    a.grid(axis="y",color="#e2e8eb")
    a.set_axisbelow(True)
    a.set_yticks(range(50,101,10))
    a.set_ylim(46,102)
    a.axhline(100*d["ideal"]["passive"],lw=1.5,color=ink,ls="--")
    a.tick_params(length=0,pad=6)
ax.set_title("A    Independent pump jitter",loc="left",weight="bold",fontsize=11)
ax.set_ylabel("Correct per scheduled sign (%)")
ax.plot(LEVELS,[100*d["slow"][str(x)]["equal"] for x in LEVELS],"o-",lw=2,color=green,label="Measure both phases")
ax.plot(LEVELS,[100*d["slow"][str(x)]["raw"] for x in LEVELS],"o-",lw=2,color=rust,label="Signal phase only")
ax.set_xticks(LEVELS)
ax.set_xlabel("Pump phase standard deviation (degrees)",labelpad=7)
ax.legend(frameon=False,loc="lower left",fontsize=10)
ax.text(35.9,84,"Passive control   87.6%",ha="right",fontsize=9.5)
bx.set_title("B    Fully random pump, 65,536 signs",loc="left",weight="bold",fontsize=11)
keys=["raw","half","limit","equal","twice","perfect"]
y=[100*d["stream"]["overall"][k] for k in keys]
for j,a in enumerate(y):
    c=green if j else rust
    bx.vlines(j,46,a,lw=3,color=c,alpha=.27)
    bx.plot(j,a,"o",color=c,ms=8)
    bx.text(j,a+(-3 if j in (1,2) else 1.6),f"{a:.1f}",color=c,ha="center",
            va="top" if j in (1,2) else "bottom",weight="bold",fontsize=9.5)
bx.set_xticks(np.arange(len(y)),["Off","½","⅔","1","2","Exact"])
bx.set_xlim(-.48,len(y)-.52)
bx.set_xlabel("Reference sensitivity relative to signal",labelpad=7)
fig.text(.075,.035,"A uses 4,096 paired starts per setting. B uses 16 successive packets per stream. Read noise is integrated analytically.",fontsize=9)
fig.savefig(HERE/"reference.png",dpi=175,facecolor="white")
