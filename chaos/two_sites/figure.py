"""Plot time registration, measured signs and the replay's mask cost."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compare import register, average, TICKS
from reduction import HERE, profiles
from corrected import corrected


def main():
    s = corrected(profiles())
    lag,_,fit = register(s)
    t = .016*(TICKS-int(fit.anchor.iloc[0]))
    a = s["low"][TICKS]
    b = average(s["wb"],lag+16*TICKS[0],len(TICKS))
    q = pd.read_csv(HERE/"corrected_slots.csv").iloc[:250]
    df = pd.read_csv(HERE/"replays.csv").groupby("gain",sort=False)
    navy, blue, red, grey = "#132D47","#006C85","#C04E27","#607381"
    plt.rcParams.update({"font.size":10.5,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#bac9d0","axes.labelcolor":navy,
                         "text.color":navy,"xtick.color":grey,"ytick.color":grey})
    fig = plt.figure(figsize=(11.4,6.45),layout="constrained")
    gs = fig.add_gridspec(2,2,height_ratios=[1,1.05],hspace=.09,wspace=.065)
    ax = fig.add_subplot(gs[0,:])
    ax.axvspan(-.52,.52,color="#e1e9ed",zorder=-1)
    for k,y,col in [("Nançay",a,blue),("Westerbork",b,red)]:
        ax.plot(t,y/np.max(y),color=col,lw=1.05,label=k)
    ax.set(xlim=(t.min(),t.max()),ylim=(-.09,1.18),xlabel="Time from fitted peak (ms)",
           ylabel="Fraction of peak")
    ax.set_title("The brightest peak agrees across sites",loc="left",weight="bold")
    ax.text(.72,.80,"Excluded from scoring",fontsize=10,color=grey)
    ax.plot([.20,.62],[.77,.82],color=grey,lw=.9)
    ax.legend(loc="upper right",frameon=False,ncol=2)
    ax = fig.add_subplot(gs[1,0])
    x,y = q.nrt.to_numpy(),q.wb.to_numpy()
    idx = q.eligible.to_numpy(bool)
    select = idx & (abs(x)>=5) & (abs(y)>=5)
    ax.axhspan(-5,5,color="#eef3f6")
    ax.axhline(0,color="#b8c5cb",lw=.8)
    ax.axvline(0,color="#b8c5cb",lw=.8)
    ax.scatter(x[idx],y[idx],s=15,color=blue,alpha=.64,edgecolors="none")
    ax.scatter(x[select],y[select],s=42,color=red,zorder=3)
    ax.set_xscale("symlog",linthresh=5)
    ax.set_xticks([-50,-10,-5,0,5,10,50],labels=["−50","−10","−5","0","5","10","50"])
    ax.set(xlabel="Nançay curvature (off-burst σ)",ylabel="Westerbork curvature (σ)")
    ax.set_title("Only two slots clear both thresholds",weight="bold",loc="left")
    ax = fig.add_subplot(gs[1,1])
    v = df["same"].sum()/df["n"].sum()
    m = df["jaccard"].median()
    x = np.arange(7)
    ax.plot(x,100*v.iloc[:7],"o-",label="Sign agreement in 67 slots",c=blue)
    ax.plot(x,100*m.iloc[:7],"o-",label="Median mask overlap",c=red)
    ax.set_xticks(x,labels=["0","1×","2×","4×","8×","16×","32×"])
    ax.axhline(80,color=grey,ls="--",lw=.8,zorder=-2)
    ax.set(xlabel="Simulated Wb gain relative to anchor fit",ylabel="Percent",ylim=(-5,106))
    ax.set_title("A stronger copy can still change the mask",weight="bold",loc="left")
    ax.legend(frameon=False,loc="center left",bbox_to_anchor=(0,.32),fontsize=9.4)
    fig.savefig(HERE/"reference.png",dpi=165)


if __name__=="__main__":
    main()
