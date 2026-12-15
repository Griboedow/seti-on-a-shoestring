"""Angle histograms and paired phase measurements, with the same four-symbol payload."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from angles import TAU,sources

if __name__=="__main__":
    fig,ax = plt.subplots(2,3,figsize=(10.45,6.65),sharex="row",sharey="row")
    records = {name:(y[0],k[0],a[0],z[0]) for name,y,k,a,z in sources(4)}
    for j,(key,label,color) in enumerate([("independent","Independent offsets","#756b87"),
                    ("double","Doubling trajectory","#086e81"),("table31","Repeating table","#b75124")]):
        y,k,a,noise = records[key]
        y = (y-a+np.deg2rad(3)*noise)%TAU/TAU
        v = (4*y)%1
        bins = np.linspace(0,1,33)
        ax[0,j].hist(y,bins=bins,color=color,alpha=.88,edgecolor="white",lw=.5)
        ax[0,j].set_title(label,weight="bold",loc="left",pad=9,fontsize=12,color=color)
        for t in (0,.25,.5,.75,1):
            ax[0,j].axvline(t,lw=.8,ls="--",color="#536674")
        ax[0,j].set(xticks=[0,.25,.50,.75,1],ylim=(0,64),yticks=[0,20,40,60],xlabel="Measured phase (turns)")
        ax[1,j].scatter(v[:-1],v[1:],color=color,s=4,edgecolors="none",alpha=.46)
        for origin in [0,.5]:
            ax[1,j].plot([origin,origin+.5],[0,1],color="#243743",lw=1,ls="--")
        ax[1,j].set(xticks=[0,.25,.50,.75,1],yticks=[0,.25,.50,.75,1],
                    xlim=(-.02,1.02),ylim=(-.02,1.02),xlabel="Current fractional phase")
    for a in ax.flat:
        a.spines[:].set_visible(False)
        a.tick_params(length=0,pad=5)
        a.grid(axis="y",alpha=.17)
        a.set_axisbelow(True)
    ax[0,0].set_ylabel("Samples",labelpad=9)
    ax[1,0].set_ylabel("Next fractional phase",labelpad=9)
    fig.subplots_adjust(left=.085,right=.98,bottom=.095,top=.81,hspace=.38,wspace=.115)
    fig.text(.085,.935,"A uniform-looking angle can still predict the next fractional phase",weight="bold",fontsize=15)
    fig.text(.085,.88,"Simulated four-sector signals, 1,000 symbols each, 3° rms phase error. Plots use the known origin for illustration.",
             fontsize=10,color="#364955")
    fig.savefig("sectors.png",dpi=165)
