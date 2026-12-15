"""Compare the time series, variable colors and later single-band amplitudes."""
import os
from sample import ROOT, CACHE
os.environ.setdefault("MPLCONFIGDIR", str(CACHE / "mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from analyze import H, TAU, fit, load_data, matched, write

INK = "#172F46"
DIM = "#536B80"
BLUE = "#0071A9"
RED = "#BD5429"
GOLD = "#D09200"
TEAL = "#007963"
LIGHT = "#CCD7E1"
GRAY = "#8B9DAE"
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.5, "text.color":INK,
                     "axes.labelcolor":INK, "axes.edgecolor":LIGHT, "xtick.color":DIM,
                     "ytick.color":DIM, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.titleweight":"bold", "axes.titlepad":10, "axes.titlesize":13,
                     "axes.axisbelow":True, "legend.frameon":False, "legend.fontsize":9})


def example(ax, scans, name, letter):
    b = scans[(scans.name==name) & (scans.run=="four") & (scans.season==1)]
    phi, y2, e2, y3, e3 = matched(b)
    r = fit(phi,y2,e2)
    x = (phi-r["phase"]+.5)%1-.5
    grid = np.linspace(-.5,.5,301)
    ax.axhline(0,color=LIGHT,lw=.8)
    for v,e,col,band in ((y2,e2,BLUE,"W2"),(y3,e3,RED,"W3")):
        m = fit(phi,v,e)
        ax.errorbar(x,(v-m["mean"])/r["amp"],e/r["amp"],fmt="o",ms=4.8,
                    markeredgecolor="white",mew=.45,color=col,elinewidth=.85,alpha=.87)
        ax.plot(grid,np.real((m["z"]/r["z"])*np.exp(-1j*TAU*grid)),lw=2.2,
                color=col,label=band+" fit")
    if name=="AM Her":
        ax.plot(grid,np.real(H*np.exp(-1j*TAU*grid)),ls=(0,(4,2)),lw=2,color=TEAL,
                label="W3 from LHS 1817")
    ax.set(title="",xlim=(-.515,.515),ylim=(-2.38,2.95),yticks=[-2,-1,0,1,2],xticks=[-.5,-.25,0,.25,.5],
           xlabel="Orbital phase relative to fitted W2 peak (cycles)")
    ax.set_title(f"{letter}   {name}   ·   {len(x)} matched scans",loc="left")
    ax.legend(loc="upper left",ncol=3,handlelength=1.6,columnspacing=1.25,borderaxespad=.3)
    ax.grid(axis="y",color="#E9EFF4",lw=.8)


def ratio_panel(ax, both):
    rr = both[both["both"]]
    ax.axvspan(np.angle(H)/TAU-.1,np.angle(H)/TAU+.1,
               ymin=(abs(H)/1.5-.15)/(3-.15),ymax=(1.5*abs(H)-.15)/(3-.15),
               facecolor="#D5EBE4",edgecolor=TEAL,lw=1)
    ax.scatter(both.lag,both.Habs,color=GRAY,s=18,alpha=.68,zorder=2)
    for r in rr.itertuples():
        col = TEAL if r.name=="LHS 1817" else RED
        ax.scatter(r.lag,r.Habs,c=col,s=82,marker="D" if col==TEAL else "o",
                   edgecolor="white",lw=.8,zorder=4)
        offsets = {"AM Her":(7,4),"LHS 1817":(7,-6),"BL Hyi":(-42,6),"V834 Cen":(8,3)}
        ax.annotate(r.name,(r.lag,r.Habs),xytext=offsets[r.name],textcoords="offset points",
                    color=col,size=10,weight="bold",bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=.5))
    count = (both.Habs > 3).sum()
    ax.set(xlim=(-.51,.51),ylim=(.15,3),xticks=[-.5,-.25,0,.25,.5],
           xlabel="W3 peak minus W2 peak (cycles)",ylabel="Variable W3 / W2 flux density")
    ax.set_title("C   Which spectra pass the color and phase cuts?",loc="left")
    ax.grid(color="#E9EFF4",lw=.8)
    ax.text(.98,.96,f"{count} weak ratios above plot",color=DIM,fontsize=9,
            transform=ax.transAxes,ha="right",va="top")
    ax.text(.98,.86,"Green box = predicted range",color=TEAL,fontsize=9,
            transform=ax.transAxes,ha="right",va="top")


def change_panel(ax, d):
    good = d[(d.later_n>=5)&(d.later_inject_detect>=.8)&d.frac2.notna()].copy()
    good["decline"] = good.frac2 / good.later_frac
    write(good[["name","group","frac2","later_n","later_frac","later_noise_median",
                "later_inject_detect","later_debiased_rms","decline"]].sort_values(
                    "decline",ascending=False),"decline.csv")
    ax.plot([.20,75],[.20,75],color=GRAY,ls="--",lw=1.1)
    styles = {"polar":(RED,"o"),"detached":(BLUE,"o"),"target":(TEAL,"D"),"nearby":(INK,"^")}
    for label,g in good.groupby("group"):
        col,marker = styles[label]
        ax.scatter(g.frac2*100,g.later_frac*100,color=col,marker=marker,s=67 if label=="target" else 45,
                   edgecolor="white",lw=.75,zorder=4)
    for name,offset in {"AM Her":(-45,6),"LHS 1817":(8,-2),"Wolf 1130":(6,-6),
                        "RR Cae":(9,3),"BL Hyi":(-37,7),"LTT 560":(6,-5)}.items():
        r = good[good.name==name].iloc[0]
        ax.annotate(name,(100*r.frac2,100*r.later_frac),xytext=offset,textcoords="offset points",
                    color=styles[r.group][0],weight="bold" if name=="LHS 1817" else "normal",size=9.5)
    ax.set(xscale="log",yscale="log",xlim=(.20,75),ylim=(.30,64),
           xlabel="First four-band W2 semiamplitude (%)",ylabel="Median later W2 semiamplitude (%)")
    for axis in (ax.xaxis,ax.yaxis):
        axis.set_ticks([.5,1,2,5,10,20,50],labels=["0.5","1","2","5","10","20","50"])
    ax.grid(color="#E9EFF4",lw=.8)
    ax.set_title("D   How much of the W2 modulation persisted?",loc="left")
    items = [Line2D([],[],color=styles[k][0],marker=styles[k][1],lw=0,label=lab,ms=5)
             for k,lab in [("detached","Detached"),("polar","Polar"),("nearby","UV comparison")]]
    ax.legend(handles=items,loc="upper left",borderaxespad=.2,handlelength=1.1,labelspacing=.25)


def main():
    _, scans = load_data()
    p = pd.read_csv(ROOT/"paired.csv")
    d = pd.read_csv(ROOT/"comparison.csv")
    fig,ax = plt.subplots(2,2,figsize=(13.2,9.2))
    fig.subplots_adjust(left=.085,right=.977,top=.88,bottom=.125,wspace=.225,hspace=.47)
    fig.text(.055,.949,"A natural parallel in AM Her, with a different variable spectrum",
             size=19,weight="bold",color=INK)
    fig.text(.055,.923,"WISE single-exposure measurements at published binary periods. Each upper panel uses its own W2 semiamplitude as one unit.",
             size=10.6,color=DIM)
    example(ax[0,0],scans,"LHS 1817","A")
    example(ax[0,1],scans,"AM Her","B")
    ax[0,0].set_ylabel("Flux change / W2 semiamplitude")
    ratio_panel(ax[1,0],p[p.group!="nearby"])
    change_panel(ax[1,1],d)
    fig.text(.055,.051,"C   Labels mark systems with both harmonics at least three estimated errors from zero. Weak amplitude ratios can be unstable.",
             color=DIM,size=9.6)
    fig.text(.055,.027,"D   At least five later W2 seasons and at least 80% median recovery of a simulated 5.6% wave. Dashed line marks equal amplitudes.",
             color=DIM,size=9.6)
    fig.savefig(ROOT/"comparison.png",dpi=168,facecolor="white")


if __name__ == "__main__":
    main()
