"""Create the angular prediction and measured replay comparison."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE = "#235099"
GREEN = "#00796E"
INK = "#162F44"
RED = "#A93E2C"


def draw():
    d = pd.read_csv(HERE/"summary.csv")
    fig,axes = plt.subplots(1,2,figsize=(11,4.6),gridspec_kw={"width_ratios":[1.,1.1]})
    fig.subplots_adjust(left=.085,right=.97,bottom=.21,top=.75,wspace=.31)
    fig.text(.028,.925,"A phase carries more information than its sign",size=17,color=INK,weight="bold")
    fig.text(.028,.855,"Ideal quadratic map  •  Synthetic phase rotations on measured PSR B1937+21 echoes",size=10.6,color=INK)
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#A8B6C2")
        ax.tick_params(length=0,color=INK,labelcolor=INK,pad=6)
        ax.grid(axis="y",color="#E0E7EC",linewidth=.75)
        ax.set_axisbelow(True)
    ax = axes[0]
    x = np.linspace(-90,90,901)
    y = 90*(1.-2*(x/90)**2)
    a = 90/np.sqrt(2)
    ax.axvspan(-a,a,color=GREEN,alpha=.09,lw=0)
    ax.axhline(0,color=INK,lw=.8)
    ax.plot(x,y,c=BLUE,lw=2.8)
    ax.scatter([-a,a],[0,0],s=36,ec="white",c=RED,zorder=4)
    ax.text(0,31,"Next sign positive",ha="center",color=GREEN,weight="bold",size=10)
    ax.text(0,-39,"Threshold at ±63.64°",ha="center",color=RED,size=10)
    ax.set(xlim=(-90,90),ylim=(-94,94),xlabel="Current phase (degrees)",ylabel="Next phase (degrees)",
           xticks=[-90,-45,0,45,90],yticks=[-90,-45,0,45,90])
    ax = axes[1]
    names = ["map","one_step","independent","binary"]
    axes[1].set(xlim=(-.5,3.5),ylim=(40,103),yticks=[40,50,60,70,80,90,100],ylabel="Correct sign forecasts (%)")
    ax.axhline(50,ls="--",color=INK,lw=.9)
    for j,(kind,offset) in enumerate((("ideal",-.16),("measured",.16))):
        for i,col in enumerate((BLUE,GREEN)):
            t = d[(d.case==kind)&(d.horizon==i+1)].set_index("generator").loc[names]
            ax.scatter(np.arange(4)+offset+(-.05 if i==0 else .05),t.accuracy*100,
                       c=col if j else "white",marker="o" if not i else "s",ec=col,lw=1.6,s=47,zorder=4)
    ax.set_xticks(np.arange(4),["Full map","One-step\nmimic","Independent\nangles","Signs\nonly"])
    ax.text(.02,.71,"○  One step      □  Two steps",color=INK,transform=ax.transAxes,size=10)
    ax.text(.02,.61,"Open marks show ideal readings",color=INK,transform=ax.transAxes,size=9)
    fig.text(.028,.033,"Filled marks use the observed phase errors. Means cover both dates, both forecast directions and 32 placements.",size=9.4,color=INK)
    fig.savefig(HERE/"angles.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    draw()
