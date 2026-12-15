"""Plot native disturbances and both sign sensitivities on the two fresh intervals."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from curve import N,WINDOWS,HERE,lift,study,design

ink="#19324b"
rust="#b74a26"
green="#007664"
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"text.color":ink,
                     "axes.labelcolor":ink,"axes.edgecolor":"#b3c2cc","xtick.color":ink,"ytick.color":ink})
fig,axes=plt.subplots(1,2,figsize=(11.5,4.85),sharey=True)
fig.subplots_adjust(left=.077,right=.975,top=.75,bottom=.235,wspace=.10)
fig.text(.077,.91,"A small frequency drift can mask a weak phase step",fontsize=16,weight="bold")
fig.text(.077,.84,"Cassini   /   DSS-25   /   250 ms samples   /   four consecutive 128-second fits per panel",fontsize=11)
t=np.arange(N)+.5
for a,key in zip(axes,WINDOWS,strict=True):
    with np.load(HERE/(key+".npz"),allow_pickle=False) as b:
        q=np.angle(study.packet(b["clean"],250,5))[1].reshape(-1,N,4)
        raw=lift(q)
    a.axhspan(-5.625,5.625,color="#eff5f5")
    for s in (-1,1):
        a.axhline(5.625*s,color=ink,ls="--",lw=1)
    for degree,color,label in [(1,rust,"Constant rate"),(2,green,"Changing rate")]:
        values=np.rad2deg(raw@design(degree)[0].T)
        lo,mid,hi=np.quantile(values,[.25,.5,.75],axis=0)
        a.fill_between(t,lo,hi,color=color,alpha=.16,lw=0)
        a.plot(t,mid,color=color,lw=1.6,label=label)
    a.set_xlabel("Seconds into each fit",labelpad=7)
    a.set_xticks(np.arange(0,129,32))
    a.set_xlim(0,128)
    a.set_title(key[1:3]+":"+key[3:]+":01 UTC",loc="left",weight="bold",fontsize=11)
    a.tick_params(length=0,pad=6)
axes[0].set_ylabel("Apparent phase step (degrees)")
axes[0].legend(loc="upper center",ncol=2,frameon=False)
axes[0].set_ylim(-26,26)
fig.text(.075,.035,"Lines show the median on unmodified measurements. Bands span the central half of the four blocks. Dashes mark the two simulated input sizes.",fontsize=9)
fig.savefig(HERE/"curvature.png",dpi=180,facecolor="white")
