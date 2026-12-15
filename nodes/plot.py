"""Summarize geometry sensitivity on the original Kepler exposures."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from response import ROOT, PRED

BLUE = "#124b72"
ORANGE = "#c55319"
TEAL = "#00796e"
DARK = "#172f3d"
GRAY = "#637684"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.edgecolor":"#b3c2ca","text.color":DARK,
                     "axes.labelcolor":DARK,"xtick.color":DARK,"ytick.color":DARK,
                     "axes.titleweight":"bold","axes.titlesize":12,"legend.frameon":False})


def names(x):
    return [f"{p.source} → {p.receiver.split()[-1]}" for p in x.itertuples()]


def main():
    fig,ax = plt.subplots(2,2,figsize=(13.5,8.7),gridspec_kw={"height_ratios":[1.1,1.]})
    fig.subplots_adjust(left=.135,bottom=.115,right=.973,top=.855,wspace=.4,hspace=.66)
    fig.text(.028,.949,"Orbital geometry can erase a predicted alignment",fontsize=20,weight="bold")
    fig.text(.03,.905,"Kepler Q0–8  /  Ten fixed directions  /  Unit beam with a 2° half-angle  /  No brightness measurements in the score",color=GRAY,fontsize=11.2)
    a = ax[0,0]
    a.set_title("A   Fraction retaining half the response",loc="left",pad=12)
    d = pd.read_csv(ROOT/"scenarios.csv").query("sigma_deg==1.5 and not observed_clock")
    p = d.pivot(index="kic",columns="eccentric_scale",values="p_half").loc[PRED.kic]
    y = np.arange(len(p))
    a.hlines(y,p[0.],p[.02],color="#bccbd2",lw=2)
    a.scatter(p[0.],y,color=BLUE,s=45,label="Circular",zorder=3)
    a.scatter(p[.02],y,color=ORANGE,marker="D",s=36,label="Eccentricity scale 0.02",zorder=3)
    a.set(yticks=y,yticklabels=names(PRED),xlim=(-.01,1.04),ylim=(9.6,-.6))
    a.set_xticks(np.arange(6)/5,labels=[f"{v}%" for v in range(0,101,20)])
    a.legend(loc="upper center",bbox_to_anchor=(.5,-.112),ncol=2,fontsize=10,handletextpad=.3)
    a.grid(axis="x",color="#e5eaed")
    a.set_axisbelow(True)
    a = ax[0,1]
    a.set_title("B   Response for published dynamical states",loc="left",pad=12)
    d = pd.read_csv(ROOT/"dynamics.csv")
    f = d[d.model=="first_fraction"]
    p = d.pivot(index="kic",columns="model",values="response").loc[f.kic]
    y = np.arange(len(p))
    a.axvline(.5,lw=1.2,ls="--",color="#9baab0")
    a.hlines(y,p.first_fraction,p.common_node,color="#bccbd2",lw=2)
    a.scatter(p.first_fraction,y,color=TEAL,s=65,label="Integrated orbits",zorder=3)
    a.scatter(p.common_node,y,color=BLUE,s=55,marker="s",label="Align nodes only",zorder=3)
    for z,v in zip(y,p.first_fraction):
        a.text(v,z+.27,f"{v:.2f}",color=TEAL,ha="center",va="center",fontsize=10)
    a.set(yticks=y,yticklabels=names(f),xlim=(-.01,1.04),ylim=(3.6,-.6))
    a.set_xticks(np.arange(6)/5)
    a.grid(axis="x",color="#e5eaed")
    a.set_axisbelow(True)
    a.legend(loc="upper center",bbox_to_anchor=(.5,-.112),ncol=2,fontsize=10,handletextpad=.3)
    a = ax[1,0]
    a.set_title("C   Change only the source orbit",loc="left",pad=12)
    d = pd.read_csv(ROOT/"eccentricity_curves.csv").query("body=='source' and component=='ecos'")
    for k,color,title in [(6541920,BLUE,"Kepler-11 d → c"),(6850504,ORANGE,"Kepler-20 b → c")]:
        p = d[d.kic==k]
        a.plot(p.element,p.response,lw=2.2,color=color,label=title)
    a.axhline(.5,lw=1.2,ls="--",color="#9baab0")
    a.grid(color="#e5eaed")
    a.set(ylim=(-.31,1.12),xlim=(-.07,.07),xlabel=r"Source $e\cos\omega$ at fixed transit times",
          ylabel="Relative response")
    a.legend(loc="lower center",fontsize=9.6,ncol=2,handlelength=1.3,columnspacing=1.2)
    a = ax[1,1]
    a.set_title("D   Kepler-11 d → c per early episode",loc="left",pad=12)
    w = pd.read_csv(ROOT/"dynamical_windows.csv").query("kic==6541920")
    m = w[["first_fraction","retimed","common_node"]].values.T
    m = np.vstack((m,w.weight2.values/w.weight2.max()))
    palette = LinearSegmentedColormap.from_list("ink",["#f0f3f5","#92c9c5",TEAL,"#00494b"])
    a.imshow(m,cmap=palette,aspect="auto",vmin=0,vmax=1)
    a.set_yticks(range(4),labels=["Integrated","Retimed","Aligned","Weight*"])
    a.set_xticks(np.arange(20),labels=np.arange(1,21),fontsize=8)
    a.set_xticks(np.arange(19)+.5,minor=True)
    a.set_yticks(np.arange(3)+.5,minor=True)
    a.grid(which="minor",color="white",lw=1.35)
    a.tick_params(which="both",length=0,pad=5)
    a.axhline(2.5,lw=5,color="white")
    a.spines["left"].set_visible(False)
    a.spines["bottom"].set_visible(False)
    a.set_xlabel("Darker = larger direct response, from 0 to ≥1",labelpad=9)
    fig.text(.03,.027,"A uses a 1.5° mutual inclination scale.  B and D use the epoch check in the text.  *Original squared weights scaled to their maximum.",color=GRAY,fontsize=10.4)
    fig.savefig(ROOT/"geometry.png",dpi=160,facecolor="white")


if __name__=="__main__":
    main()
