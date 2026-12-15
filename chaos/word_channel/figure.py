"""One erasure example and the two independent burst windows in the replay."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import channel as c
import parity

INK,BLUE,GREEN,RED = "#18364A","#235099","#00796E","#A43A33"


def draw():
    t = pd.concat([pd.read_csv(c.HERE/"summary.csv"),pd.read_csv(c.HERE/"parity_summary.csv").assign(code="parity")])
    t = t[(t.model=="local")&t.erased]
    fig,ax = plt.subplots(1,3,figsize=(12.7,4.7),gridspec_kw={"width_ratios":[1.,1.,1.15]})
    fig.subplots_adjust(left=.071,right=.982,bottom=.225,top=.75,wspace=.44)
    fig.text(.028,.915,"A fifth sign can protect four readings",size=17,color=INK,weight="bold")
    fig.text(.028,.842,"Words 0010 and 1010 differ only in their first bit. Shading marks the missing reading.",size=10.6,color=INK)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.spines[["left","bottom"]].set_color("#A8B6C2")
        a.tick_params(length=0,color=INK,labelcolor=INK,pad=6)
        a.grid(axis="y",color="#DEE7EC",linewidth=.75)
        a.set_axisbelow(True)
    for k,(p,title) in enumerate(((c.books()["map"],"Four initial signs"),(parity.books()["parity"],"With a parity sign"))):
        a = ax[k]
        a.set_title(title,size=11,weight="bold",loc="left",color=INK,pad=10)
        a.axvspan(.61,1.39,color="#DFE5EB",alpha=.85,lw=0)
        a.axhline(0,color=INK,lw=.75)
        for j,col,ls,marker in ((2,BLUE,"-","o"),(10,RED,"--","s")):
            a.plot(range(1,5),p[j],color=col,ls=ls,marker=marker,ms=7 if j==2 else 4.5,
                   lw=2.,mfc=col if j==2 else "white",label=f"{j:04b}")
        a.set(xlim=(.5,4.5),ylim=(-13,13),xticks=[1,2,3,4],yticks=[-12,-6,0,6,12],xlabel="Reading")
    ax[0].set_ylabel("Commanded angle (°)")
    ax[0].legend(frameon=False,loc="lower center",bbox_to_anchor=(.5,-.4),ncol=2,fontsize=9.5)
    a = ax[2]
    a.set_title("One known missing position",size=11,weight="bold",loc="left",color=INK,pad=10)
    keys = ["binary","map","oscillator","cyclic","parity"]
    for j,col in enumerate((BLUE,GREEN)):
        q = t[t.burst==f"B{j+1}"].set_index("code").loc[keys]
        x = np.arange(5)+.19*(2*j-1)
        a.bar(x,q.word*100,width=.36,color=col,label=f"B{j+1}")
    a.set(ylim=(0,75),yticks=[0,20,40,60],ylabel="Complete words correct (%)")
    a.set_xticks(np.arange(5),["Binary","Map","Periodic","Cyclic","Parity"],rotation=22,ha="right")
    a.legend(frameon=False,loc="upper left",ncol=2,fontsize=9.5)
    fig.text(.365,.035,"Simulated four-bit messages on 34 blocks of measured FRB 20220912A peaks.",size=9.4,color=INK)
    fig.savefig(c.HERE/"words.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    draw()
