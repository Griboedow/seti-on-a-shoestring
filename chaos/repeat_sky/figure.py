"""Compare a broad angular correlation with a repeated 21-slot command on the same samples."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from phases import HERE, bits, record
from fold import P, curve

if __name__=="__main__":
    rng = np.random.default_rng([70191,0])
    word = rng.choice([-1,1],P)
    fig,axes = plt.subplots(3,2,figsize=(10.2,6.25),sharex=True,sharey=True)
    colors = ("#186996","#b74e20")
    for j,(s,x,_) in enumerate(record(2)):
        changes = word[(np.arange(len(x))+rng.integers(P))%P]
        rng.choice([-1,1],size=len(x))
        rng.standard_normal(len(x))
        for col,angle in enumerate([0,15]):
            ax = axes[j,col]
            y = curve(bits(x,2,angle*changes[:,None])).min(axis=1)
            p = np.arange(1,len(y)+1)
            for k in range(1,11):
                ax.axvline(P*k,color="#c3cfd5",lw=.8,ls="--")
            ax.axhline(0,color="#8295a1",lw=.7)
            ax.plot(p,y,lw=1.2,color=colors[col])
            ax.scatter(p[P-1::P],y[P-1::P],s=17,edgecolors="white",lw=.45,color=colors[col],zorder=4)
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0,pad=5)
            ax.set(ylim=(-.69,1.08),xlim=(0,216),yticks=[-.5,0,.5,1.],xticks=[0,21,63,105,147,189])
            if not col:
                ax.set_ylabel("B"+str(j+1),rotation=0,labelpad=15,weight="bold")
            if j==2:
                ax.set_xlabel("Delay in samples (16 µs each)",labelpad=7)
    for a,title,color in zip(axes[0],["Measured polarization signs","With a repeated ±15° rotation"],colors):
        a.set_title(title,loc="left",weight="bold",fontsize=13,color=color,pad=9)
    fig.subplots_adjust(left=.095,right=.98,top=.855,bottom=.115,wspace=.10,hspace=.13)
    fig.text(.095,.947,"FRB 20220912A    /    Smaller of the two frequency-set correlations",fontsize=14,weight="bold")
    fig.text(.095,.903,"Dots mark multiples of 21 samples (336 µs). The added word is one of 24 trials.",fontsize=10,color="#364955")
    fig.savefig(HERE/"repeat.png",dpi=170)
