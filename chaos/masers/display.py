"""Descriptive fixed-filter field correlations and plots from archived summaries."""
import sys
import numpy as np
from voltage import BASE, FS, HERE, LINES, read, write
from bands import build
from search import locked


def points(stage,data):
    for line,z in data.items():
        for lag in range(1,17):
            for pol,x in enumerate(z):
                a,b = x[...,:-lag],x[...,lag:]
                avg = lambda v:v.mean(axis=(-2,-1))
                r = np.abs(avg(b*a.conj()))/np.sqrt(avg(abs(a)**2)*avg(abs(b)**2))
                yield dict(stage=stage,line=line,pol=pol,lag=lag,us=lag*BASE*1e6/FS,
                           centre=r[0],left=r[1],right=r[2],pairs=a.shape[1]*a.shape[2])


def draw():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    a,b,c = "#147974","#293e67","#bf4e30"
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,
                         "axes.edgecolor":"#9eaabd","text.color":"#1d3043",
                         "axes.labelcolor":"#1d3043","font.size":9.5})
    fig,ax = plt.subplots(1,3,figsize=(11.8,3.75),gridspec_kw={"width_ratios":[.87,1.1,1.]})
    fig.subplots_adjust(left=.065,bottom=.18,right=.975,top=.75,wspace=.35)
    fig.suptitle("W3(OH)    /    A narrow line explains the apparent phase pattern",
                 ha="left",x=.025,y=.965,size=15,weight="bold")
    t = pd.read_csv(HERE/"test.csv")
    f = pd.read_csv(HERE/"fixed_band.csv")
    x = np.arange(len(t))
    for j,(s,col) in enumerate(zip(("A","B"),(b,a))):
        ax[0].bar(x+(j-.5)*.37,t["ratio_"+s.lower()],width=.35,color=col,label="Scan "+s)
        df = f[(f.stage == s) & (f.line == 1665) & (f.pol == 0)]
        ax[1].plot(df.us/1e3,df.centre,".-",c=col,label="Scan "+s)
        ax[1].plot(df.us/1e3,df[["left","right"]].mean(axis=1),ls=":",color=col)
    ax[0].axhline(1.5,color=c,ls="--",lw=1,label="Coverage cut")
    ax[0].set(xticks=x,xticklabels=t.line,xlabel="OH transition (MHz)",ylabel="Power / flank mean")
    ax[0].legend(frameon=False,fontsize=8)
    ax[1].set(xlabel="Separation (ms)",ylabel="Field correlation magnitude",ylim=(0,.43))
    ax[1].plot([],[],ls=":",c=b,label="Nearby bands")
    ax[1].legend(frameon=False,fontsize=8)
    sims = pd.read_csv(HERE/"surrogates.csv")
    score = t.loc[t.line==1665,"score"].iloc[0]
    ax[2].hist(sims.maximum,bins=16,color="#b4d7d4",edgecolor="white",label="199 null maxima")
    ax[2].axvline(score,c=c,lw=2,label="Measured %.3f"%score)
    ax[2].set(xlabel="Projected phase score",ylabel="Count")
    ax[2].legend(frameon=False,fontsize=8,loc="upper right")
    ax[2].set_xlim(.058,.109)
    for panel,title in zip(ax,("Spectral contrast","1665 MHz · fixed bandwidth","1665 MHz · scan B")):
        panel.set_title(title,loc="left",fontsize=11,fontweight="bold",pad=10)
        panel.tick_params(length=3,color="#9eaabd")
    fig.savefig(HERE/"summary.png",dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    if "--measure" in sys.argv:
        bank = locked()
        write("fixed_band.csv",[r for s in ("A","B") for r in points(s,build(s,bank if s=="B" else None)[1])])
    draw()
