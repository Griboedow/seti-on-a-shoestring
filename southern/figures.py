"""Plot the frozen emission search and a separate, retrospective sign check."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
COLORS=["#006C70","#BD562B"]
NAMES=["Inertial","Orbit compensated"]

def tidy(axes):
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(colors="#45535E",labelsize=9)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#EDF0F1")

def primary():
    prior=pd.read_csv(ROOT/"early.csv")
    late=pd.read_csv(ROOT/"late.csv")
    keys=["band","frame","idx","selection"]
    assert np.array_equal(prior[keys].values,late[keys].values)
    sensitivity=pd.read_csv(ROOT/"sensitivity.csv")
    fig,axes=plt.subplots(1,2,figsize=(10.8,4.35))
    a,b=axes
    for k,f in enumerate(("inertial","compensated")):
        for j in [0,1]:
            mask=(prior.frame==f)&(prior.band==j)
            label=f"{NAMES[k]}  ·  {['3.05','3.40'][j]} GHz"
            mk=["o","^"][j]
            a.scatter(prior.contrast[mask],late.contrast[mask],marker=mk,s=55,
                      facecolor=COLORS[k],edgecolor="white",linewidth=.65,zorder=3)
            g=sensitivity[(sensitivity.frame==f)&(sensitivity.band==j)]
            b.plot(g.amplitude,g.passed/g.n,marker=mk,color=COLORS[k],
                   lw=1.6,ls=["-","--"][j],label=label,ms=5)
    a.set(xlim=(-2.5,5),ylim=(-2.6,5),xlabel="First four dates",ylabel="Last five dates")
    a.plot([-2.5,5],[-2.5,5],ls="--",color="#9BA9B1",lw=1.)
    a.axhline(0,color="#546673",lw=.8)
    a.text(-2.2,-2.36,"Exact harmonics",fontsize=9,color="#41515C")
    a.text(3.13,1.43,"Selected peaks",fontsize=9,color="#41515C")
    b.set(xlim=(-.06,2.1),ylim=(-.04,1.08),xlabel="Injected integrated power / channel noise",ylabel="Fraction recovered")
    b.legend(loc="lower right",frameon=False,fontsize=8)
    a.set_title("A   •   Target minus reference score",loc="left",weight="bold",fontsize=12)
    b.set_title("B   •   Recovery at new frequencies",loc="left",weight="bold",fontsize=12)
    tidy(axes)
    fig.subplots_adjust(left=.075,bottom=.22,right=.98,top=.88,wspace=.31)
    fig.text(.075,.035,"Parkes  •  25 pairs  •  16 predictions  •  48 injections per level and model. The level at 4 is outside panel B.",
             fontsize=9,color="#45535E")
    fig.savefig(ROOT/"validation.png",dpi=160)
    plt.close(fig)

def deficit():
    z=pd.read_csv(ROOT/"deficit.csv")
    fig,axes=plt.subplots(1,2,figsize=(10.8,4.35))
    for k,part in enumerate(["original","last"]):
        blocks=[]
        for j in [0,1]:
            files=[SCR/f"{u}_b{j}.npz" for u in ["early","late"]] if k==0 else [SCR/"last"/f"total_{j}.npz"]
            for path in files:
                with np.load(path) as a:blocks.append(a["total"])
        y=np.stack(blocks)[:,2,:2].mean(axis=(0,1),dtype=np.float64)
        obs=z[(z["sample"]==part)&(z.frame=="joint")&(z.series=="contrast")].iloc[0]
        m=len(y)//2
        assert np.isclose(y[m],obs.value)
        x=np.arange(-44,45)
        ax=axes[k]
        ax.plot(1.4*x,y[m+x]/obs.grid_sd,color=COLORS[k],lw=1.65)
        ax.scatter(0,y[m]/obs.grid_sd,color=COLORS[k],s=54,zorder=4)
        ax.axvline(0,color="#82909A",lw=.9,ls="--")
        ax.axhline(0,color="#82909A",lw=.75)
        ax.set(xlim=(-60,60),ylim=(-5.,4.4),xlabel="Common offset from twice each frequency (Hz)")
        ax.set_title(["A   •   Initial 15 integrations","B   •   Unused final integration"][k],loc="left",weight="bold",fontsize=12)
        ax.text(.02,.92,f"Lower rank   {int(obs.lower_rank):,} / {int(obs.positions):,}",transform=ax.transAxes,
                 fontsize=9,color="#41515C")
    axes[0].set_ylabel("Joint contrast / grid scatter")
    tidy(axes)
    fig.subplots_adjust(left=.075,bottom=.22,right=.98,top=.88,wspace=.19)
    fig.text(.075,.035,"A retrospective check  •  The two motions predict different receiver channels. The final row shares the original dates.",
             fontsize=9,color="#45535E")
    fig.savefig(ROOT/"deficit.png",dpi=160)
    plt.close(fig)

if __name__=="__main__":
    primary()
    if (ROOT/"deficit.csv").exists():deficit()
