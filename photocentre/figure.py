"""Plot the mass versus light constraint and the nearby-star colour check."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fit import ROOT, DA, data, solve

NAVY, TEAL, ORANGE = "#152e42", "#067972", "#b85222"


def main():
    _,_,_,_,x,y,*_ = data()
    f = pd.read_csv(ROOT/"fits.csv").iloc[0]
    c = pd.read_csv(ROOT/"colours.csv").iloc[0]
    stars = pd.read_csv(ROOT/"comparison_stars.csv")
    da = DA()
    beta = np.linspace(0.,.113,130)
    orbit = [solve(x,y,da,beta=b)[0]["mass"] for b in beta]
    mass = np.linspace(.50,1.11,150)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.2,"text.color":NAVY,
                         "axes.labelcolor":NAVY,"xtick.color":NAVY,"ytick.color":NAVY,
                         "axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#9eaeb7","figure.facecolor":"white"})
    fig,(ax,bx) = plt.subplots(1,2,figsize=(11.6,4.4))
    fig.subplots_adjust(left=.077,right=.982,bottom=.18,top=.75,wspace=.25)
    fig.text(.017,.93,"LHS 1817   /   How much light comes from the white dwarf?",fontsize=16,weight="bold")
    fig.text(.017,.855,"The orbital fit and the hydrogen-atmosphere model agree near 7.3% of Gaia G light.",fontsize=11)
    for a in ax,bx:
        a.grid(axis="y",color="#e2e8ec",lw=.8)
        a.set_axisbelow(True)
        a.tick_params(length=3)
    ax.set_title("Two constraints on companion mass",fontsize=11.4,loc="left",weight="bold")
    ax.plot(beta*100,orbit,color=TEAL,lw=2.5)
    ax.plot(da.beta(mass,f.parallax_mas)*100,mass,color=ORANGE,lw=2.5)
    ax.scatter([f.beta*100],[f.mass],color=NAVY,s=56,edgecolor="white",zorder=4)
    ax.text(.35,.785,"Astrometry + velocities",color=TEAL,weight="bold",fontsize=9.7)
    ax.text(4.95,1.066,"HST + DA model",color=ORANGE,weight="bold",fontsize=9.7)
    ax.annotate("0.804 solar masses",xy=(f.beta*100,f.mass),xytext=(4.8,.59),ha="center",
                arrowprops=dict(arrowstyle="-",color=NAVY,lw=.9),fontsize=9.7)
    ax.set(xlim=(0,11.5),ylim=(.47,1.15),xlabel="White dwarf share of G light (%)",ylabel="White dwarf mass (solar masses)")
    bx.set_title("Blue excess relative to nearby red stars",fontsize=11.4,loc="left",weight="bold")
    bins = np.arange(-.46,.46,.017)
    hist = bx.hist(stars.BP_RP_residual,bins=bins,color="#b8cbd7",edgecolor="white",linewidth=.45)
    size=hist[0].max()
    bx.axvline(c.predicted_resid_before,color=ORANGE,lw=2.4)
    bx.axvline(c.predicted_resid_after,color=TEAL,lw=2.4)
    bx.text(-.31,size*.97,"Combined\nlight",color=ORANGE,weight="bold",fontsize=9.5,va="top")
    bx.text(.13,size*.79,"After WD\nsubtraction",color=TEAL,weight="bold",fontsize=9.5,va="top")
    bx.annotate("",xy=(c.predicted_resid_after,size*.84),xytext=(.13,size*.75),
                arrowprops=dict(arrowstyle="->",color=TEAL,lw=1.2))
    bx.set(xlim=(-.405,.371),ylim=(0,1.11*size),xlabel="BP − RP residual (mag)",ylabel="Comparison stars per bin")
    fig.text(.077,.035,"The colour comparison checks the model. Activity and metallicity can also change the blue flux.",
             fontsize=9.3,color="#486276")
    fig.savefig(ROOT/"photocentre.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    main()
