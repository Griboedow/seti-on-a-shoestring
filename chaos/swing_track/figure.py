"""A two-feed power reconstruction on independent frequency sets."""
import matplotlib.pyplot as plt
import json
import numpy as np
from reconstruct import HERE,bin_time,exposure,N


def draw():
    note=json.loads((HERE/"reconstruction.json").read_bytes())["readout"]["8"]
    b=np.load(HERE/"profiles.npz",allow_pickle=False)
    t=(np.arange(N//8)+.5-N/16)*.02048
    use=slice(note["lo"],note["hi"])
    tx=t[use]
    fig,ax=plt.subplots(2,1,figsize=(10,5.6),sharex=True,gridspec_kw={"height_ratios":[1.45,1.]})
    fig.subplots_adjust(left=.11,right=.965,top=.785,bottom=.18,hspace=.13)
    fig.text(.028,.924,"FRB 20221022A   ·   A polarization swing from feed powers alone",
             fontsize=15.8,weight="bold")
    fig.text(.028,.85,"CHIME   /   745 frequency channels   /   20.48 µs averages   /   relative orientation",
             color="#3d5164",fontsize=10.6)
    p=bin_time(b["primary"][0],8)[:,use]
    angle=np.unwrap(np.angle(p),axis=1)*90/np.pi
    angle[1]-=180*np.rint(np.median(angle[1]-angle[0])/180)
    angle-=np.median(angle)
    for j,c in enumerate(["#066c90","#d16b32"]):
        ax[0].plot(tx,angle[j],".-",lw=1,ms=4,c=c,alpha=.88,label=["372 even","373 odd"][j])
    ax[0].legend(loc="best",fontsize=9,frameon=False)
    ax[0].set_ylabel("Position angle (°)")
    for k,color,title in (("primary","#176d69","Published |RM|"),("wrong","#967097","Half |RM|")):
        x,off=bin_time(b[k],8)
        sigma=np.sqrt((abs(off)**2).mean(axis=1)/2)
        ax[1].plot(t,(abs(x)/sigma[:,None]).min(axis=0),c=color,lw=1.25,label=title)
    ax[1].legend(loc="best",fontsize=9,frameon=False)
    ax[1].set_xlabel("Time from the 32-sample intensity maximum (ms)")
    ax[1].set_ylabel("Weaker-set S/N")
    ax[1].axhline(5,ls="--",lw=.8,c="#565f68")
    ax[1].set_xlim(tx.min()-.35,tx.max()+.35)
    ax[1].set_ylim(bottom=0)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.axvspan(tx[0]-.01024,tx[-1]+.01024,color="#257bab",alpha=.065)
        a.grid(axis="y",lw=.6,c="#e1e6ea")
        a.set_axisbelow(True)
    fig.text(.028,.034,"Shading marks the longest run above threshold in both sets. Absolute orientation and the direction of rotation are ambiguous.",
             fontsize=9.1,color="#3d5164")
    fig.savefig(HERE/"swing.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    draw()
