"""Measured error rates versus order visibility, using aggregate statistics only."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from source import HERE

if __name__=="__main__":
    fig,ax = plt.subplots(1,2,figsize=(10.6,4.7))
    e = pd.read_csv(HERE/"errors.csv")
    v = pd.read_csv(HERE/"measured.csv")
    for j,k in enumerate([1,2]):
        color = ["#146c84","#b24b2e"][j]
        err = e[(e.setup==k)&(e["mode"]=="mixed")]
        z = v[(v.setup==k)&(v["mode"]=="mixed")]
        fixed = v[(v.setup==k)&(v["mode"]=="fixed")]
        x = np.arange(5)+(j-.5)*.36
        ax[0].bar(x,100*err.rate,width=.34,color=color,label="Layout "+str(k))
        for a,b in zip(x,err.rate):
            ax[0].text(a,b*100+.9,f"{100*b:.1f}",ha="center",fontsize=9,color=color)
        for t,marker,style in [(fixed,"o","--"),(z,"o","-")]:
            ax[1].plot(t.deg,t.eight_min,marker=marker,lw=1.75,ls=style,ms=5,color=color,
                       mfc="white" if style=="--" else color)
    ax[0].set(xticks=range(5),xticklabels=["−40°","−20°","0°","+20°","+40°"],ylim=(0,54))
    ax[0].legend(loc="upper center",frameon=False,fontsize=9)
    ax[0].set_title("Bit errors with switching (%)",loc="left",weight="bold",pad=12)
    ax[1].set(xticks=[0,20,40],xticklabels=["0°","+20°","+40°"],ylim=(-.12,1.08),xlim=(-2,42))
    ax[1].axhline(.30,lw=1,ls=":",color="#5c6e7c")
    ax[1].text(41,.33,"Detection threshold",ha="right",color="#50606b",fontsize=9)
    ax[1].set_title("Weakest later eightfold phase projection",loc="left",weight="bold",pad=12)
    for a in ax:
        a.spines[:].set_visible(False)
        a.tick_params(length=0,pad=5)
        a.grid(axis="y",alpha=.22)
        a.set_axisbelow(True)
        a.set_xlabel("Receiver offset from the focal direction",labelpad=9)
    fig.subplots_adjust(left=.055,right=.98,bottom=.15,top=.75,wspace=.20)
    fig.text(.055,.923,"An eight-phase radio link viewed from different directions",fontsize=15,weight="bold")
    fig.text(.055,.858,"Fixed focusing gave zero measured bit errors in every layout. On the right, dashed lines show fixed focusing.",fontsize=10,color="#364955")
    fig.savefig(HERE/"directions.png",dpi=170)
