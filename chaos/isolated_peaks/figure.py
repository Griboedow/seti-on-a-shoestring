"""Observed Vela contrast and relative phase next to the communication replay."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from intensity import HERE,H,windows

INK,BLUE,GREEN,RED = "#18364A","#235099","#00796E","#A43A33"


def draw():
    words = pd.read_csv(HERE/"words.csv")
    p = pd.read_csv(HERE/"peaks.csv")
    d = pd.read_csv(HERE/"offsets.csv")
    t = p[p.keep].merge(d,on=["group","spin","offset"],validate="one_to_one")
    fig,ax = plt.subplots(1,3,figsize=(13.5,4.7),gridspec_kw={"width_ratios":[1.25,1.,1.2]})
    fig.subplots_adjust(left=.058,right=.982,bottom=.22,top=.75,wspace=.31)
    fig.text(.028,.915,"Higher peak contrast did not recover the phase rule",size=17,color=INK,weight="bold")
    fig.text(.028,.842,"Parkes P981    /    128 rotations    /    211 accepted peaks    /    2276–2332 MHz channel centers",size=10.6,color=INK)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.spines[["left","bottom"]].set_color("#A8B6C2")
        a.tick_params(length=0,color=INK,labelcolor=INK,pad=6)
        a.grid(axis="y",color="#DEE7EC",linewidth=.75)
        a.set_axisbelow(True)
    with np.load(HERE/"intensity.npz") as f:
        n = int(t.spin.iloc[0])
        i, = np.flatnonzero(f["spin"]==n)
        v,q = f["v"][i],f["q"][i]
    a = ax[0]
    time = np.arange(-H,H)/1000.
    a.plot(time,uniform_filter1d(v[2],48),lw=1.6,color=INK)
    for j,(r,x,y) in enumerate(windows("A",n,v,q)):
        for mask in np.split(y,[r["left"]]):
            a.axvspan(time[mask[0]],time[mask[-1]],color=BLUE,alpha=.16,lw=0)
        a.axvspan(time[x[0]],time[x[-1]],color=GREEN,alpha=.35,lw=0)
    a.set(xlim=(-1.5,1.5),ylim=(-.65,5.4),xticks=[-1.5,-.75,0,.75,1.5],
          xlabel="Time from predicted center (ms)",ylabel="Smoothed intensity (noise units)")
    a.set_title(f"First accepted rotation, {n}",size=11,color=INK,weight="bold",loc="left",pad=10)
    a.text(.03,.91,"Peaks",color=GREEN,transform=a.transAxes,weight="bold")
    a.text(.26,.91,"Reference bins",color=BLUE,transform=a.transAxes,weight="bold")
    a = ax[1]
    a.set_title("Measured phase offsets",size=11,color=INK,weight="bold",loc="left",pad=10)
    a.axvline(25,color="#738596",lw=1.,ls="--")
    a.set(xlim=(-2,100),xlabel="Peak excess fraction (%)",ylabel="Angle difference (°)")
    for k,color in zip(("A","B"),(BLUE,GREEN)):
        f = t[t.group==k]
        y = abs((f.a-f.b+90.)%180.-90.)
        a.scatter(100*f.f,y,color=color,s=15,lw=0,alpha=.75,label=k)
    a.set_ylim(bottom=0.)
    a.legend(frameon=False,loc="upper right",ncol=2,fontsize=9.5)
    a = ax[2]
    a.set_title("Simulated words, one loss",size=11,color=INK,weight="bold",loc="left",pad=10)
    keys = ["binary","map","oscillator","cyclic","parity"]
    for j,(name,col) in enumerate(zip(("A","B"),(BLUE,GREEN))):
        q = words[(words.burst==name)&(words.model=="local")&words.erased].set_index("code").loc[keys]
        a.bar(np.arange(5)+.19*(2*j-1),q.word*100,width=.36,color=col,label=name)
    a.set(ylim=(0,56),yticks=[0,10,20,30,40,50],ylabel="Complete words correct (%)")
    a.set_xticks(np.arange(5),["Binary","Map","Periodic","Cyclic","Parity"],rotation=22,ha="right")
    a.legend(frameon=False,loc="upper left",ncol=2,fontsize=9.5)
    fig.text(.028,.03,"A and B are separate intervals of one observation. The simulated receiver knows the estimated rotating fraction and the lost position.",size=9.4,color=INK)
    fig.savefig(HERE/"vela.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    draw()
