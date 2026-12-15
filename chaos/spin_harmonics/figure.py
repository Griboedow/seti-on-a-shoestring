"""Visualize two phase-identical profiles and the measured photon split classification."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
BLUE,GREEN,INK,GRAY = "#235099","#00796E","#18364A","#667D8B"


def draw():
    t = pd.read_csv(HERE/"photon_trials.csv")
    t = t[t.stage!="A"]
    fig,ax = plt.subplots(1,3,figsize=(13.,4.9),gridspec_kw={"width_ratios":[1.25,1.,1.]})
    fig.subplots_adjust(left=.065,right=.979,bottom=.22,top=.75,wspace=.31)
    fig.text(.028,.915,"Two different pulses can have the same harmonic phases",size=17,color=INK,weight="bold")
    fig.text(.028,.842,"Illustrative profiles and simulated path changes on 6,101 measured NICER spins",size=11,color=INK)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.spines[["left","bottom"]].set_color("#A8B6C2")
        a.tick_params(length=0,color=INK,labelcolor=INK,pad=6)
        a.grid(axis="y",color="#DEE7EC",linewidth=.75)
        a.set_axisbelow(True)
    x = np.linspace(-144.,216.,600)
    def pulse(y):
        return 1.+.8*np.cos(np.deg2rad(y))+.5*np.cos(2*np.deg2rad(y))
    a = ax[0]
    a.set_title("Example at a 36° shift",loc="left",weight="bold",size=11,color=INK,pad=10)
    a.plot(x,pulse(x),color=GRAY,lw=1.5,ls="--",label="Original")
    a.plot(x,pulse(x-36),color=BLUE,lw=2.4,label="Rigid")
    a.plot(x,(pulse(x)+pulse(x-72))/2,color=GREEN,lw=2.4,label="Split")
    a.set(xlim=(x[0],x[-1]),xticks=[-120,-60,0,60,120,180],xlabel="Spin phase (°)",ylabel="Illustrative photon rate",ylim=(0,2.6))
    a.legend(frameon=False,ncol=3,loc="lower center",bbox_to_anchor=(.5,-.4),fontsize=9.4,columnspacing=1.0)
    for a,deg in zip(ax[1:],(22.5,45.)):
        a.set_title(f"Applied scale {deg:g}°",loc="left",weight="bold",size=11,color=INK,pad=10)
        a.axhline(.9,ls="--",lw=1.,color=GRAY)
        a.axvline(.9,ls="--",lw=1.,color=GRAY)
        for obj,shape in (("Her_X-1","o"),("Cen_X-3","^")):
            for k,c in (("rigid",BLUE),("split",GREEN)):
                q = t[(t.name==obj)&(t.kind==k)&(t.scale==deg)]
                a.scatter(q.ratio_even,q.ratio_odd,marker=shape,s=25,color=c,alpha=.78,edgecolors="white",linewidth=.3)
        p = (.80,1.10) if deg<30 else (.25,1.12)
        a.set(xlim=p,ylim=p,xlabel="Ratio with even phase detector")
        if deg<30:
            a.set_ylabel("Ratio with odd phase detector")
            a.text(.81,1.069,"Mixed",color=GRAY,size=9)
        else:
            a.text(.29,1.03,"Mixed",color=GRAY,size=9)
            a.text(.29,.80,"Split",color=GREEN,weight="bold")
    fig.text(.39,.061,"Circles show Her X-1 and triangles show Cen X-3. Dashed lines mark the 0.90 amplitude-ratio test.",size=9.3,color=INK)
    fig.savefig(HERE/"phase.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    draw()
