"""Display the preselected phase precision and the common-origin control."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).parent
if __name__=="__main__":
    fig,axes = plt.subplots(1,2,figsize=(10.2,4.7),sharey=True)
    df = pd.read_csv(HERE/"confirmation.csv")
    palette = ["#006e74","#bc5535"]
    for j,(label,title,chosen) in enumerate([("sum","Sum of both polarizations",7),
                                            ("opposite","Opposite phase rotations",8)]):
        ax = axes[j]
        ax.axhline(95,color="#8391a0",lw=1.)
        ax.axvspan(chosen-.21,chosen+.21,color="#d8e6e9")
        for (day,f),color in zip(df[(df.method==label)&(df.window=="near")].groupby("mjd"),palette):
            ax.plot(f.bits,100*f.common_fraction,ls="--",lw=1.3,color=color)
            ax.plot(f.bits,100*f.fraction,"o-",ms=4,color=color,label="MJD "+str(day))
        ax.text(chosen,.14*100," "+str(chosen)+" bits",rotation=90,ha="center",va="bottom",fontsize=10)
        ax.set_title(title,loc="left",fontsize=13,weight="bold",pad=10)
        ax.spines[:].set_visible(False)
        ax.set(xlim=(.65,12.35),ylim=(-2,104),xticks=range(1,13),yticks=[0,25,50,75,95])
        ax.tick_params(length=0,pad=5)
        ax.set_xlabel("Bits per angle, with full magnitudes retained",labelpad=9)
        ax.grid(axis="y",alpha=.22)
    axes[0].set_ylabel("Guaranteed unchanged signs (%)",labelpad=10)
    axes[1].legend(frameon=False,loc="lower right",fontsize=9)
    fig.subplots_adjust(left=.09,right=.98,bottom=.15,top=.765,wspace=.10)
    fig.text(.09,.92,"PSR B1937+21    /    Robustness to the choice of phase zero",fontsize=14,weight="bold")
    fig.text(.09,.856,"98 held-out pulses per date. Solid lines allow a separate origin per pair. Dashed lines use one shared origin.",fontsize=10,color="#364955")
    fig.savefig(HERE/"precision.png",dpi=170)
