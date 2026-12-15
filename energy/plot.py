"""Photon locations and persistent-shock limits in the two Swift observations."""
import os
from retrieve import CACHE, ROOT
os.environ.setdefault("MPLCONFIGDIR",str(CACHE/"runtime"/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

INK, DIM, GRID = "#142D43","#506981","#DDE6EE"
SOFT, HARD, TEST, TEAL = "#398ABB","#CA461C","#8B427B","#006E62"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.2,"text.color":INK,
    "axes.labelcolor":INK,"xtick.color":DIM,"ytick.color":DIM,"axes.edgecolor":GRID,
    "axes.spines.top":False,"axes.spines.right":False,"axes.titleweight":"bold",
    "axes.axisbelow":True,"legend.frameon":False,"legend.fontsize":9})


def sky(ax,d,p):
    ax.set_aspect("equal")
    ax.set(xlim=(61,-61),ylim=(-61,61),xticks=[50,25,0,-25,-50],yticks=[-50,-25,0,25,50],
           xlabel="East offset (arcsec)")
    ax.grid(color="#F0F3F6",lw=.8)
    for r,style in [(10,"--"),(20,"-")]:
        ax.add_patch(Circle((0,0),r*p.pix_arcsec,ec="#8D9FAE",lw=1,ls=style,fc="none"))
    for low,high,col,m,size in [(30,300,SOFT,"o",21),(300,800,HARD,"D",45)]:
        q = d[(d.pi>=low)&(d.pi<high)]
        ax.scatter(q.east,q.north,s=size,c=col,marker=m,edgecolor="white",lw=.4,alpha=.84)
    ax.scatter([0],[0],marker="+",s=130,color=INK,lw=1.6,zorder=5)
    ax.scatter([p.field_east],[p.field_north],marker="s",s=150,edgecolor=TEAL,
               facecolor="none",lw=1.6,zorder=4)
    ax.annotate("LHS 1817",(0,0),xytext=(12,13),textcoords="offset points",size=9.4,
                bbox=dict(fc="white",ec="none",alpha=.85,pad=.4),color=INK)
    if p.year==2006:
        ax.annotate("Field source",(p.field_east,p.field_north),xytext=(0,-23),ha="center",
                    textcoords="offset points",size=9.2,color=TEAL)
    nhard = ((d.pi>=300)&(d.pi<800)&(d.radius_px<=20)).sum()
    ax.set_title(f"{p.year}   ·   {nhard} hard events inside 47″",loc="left",pad=10,fontsize=11.5)


def main():
    e = pd.read_csv(ROOT/"events.csv")
    pos = pd.read_csv(ROOT/"positions.csv")
    q = pd.read_csv(ROOT/"limits.csv")
    d = q[(q.obs=="combined")&(q.radius_px==20)]
    fig,ax = plt.subplots(1,3,figsize=(14.5,5.25),gridspec_kw={"width_ratios":[1,1,1.18]})
    fig.subplots_adjust(left=.056,right=.976,bottom=.22,top=.76,wspace=.265)
    fig.text(.046,.912,"LHS 1817 lacked the hard X-rays expected from a persistent hot shock",size=17.5,weight="bold")
    fig.text(.046,.848,"Swift/XRT events at each epoch's predicted position. Four of the five hard events in the main aperture cluster near a separate field source.",size=10.6,color=DIM)
    for i,p in enumerate(pos.itertuples()):
        sky(ax[i],e[e.year==p.year],p)
    ax[0].set_ylabel("North offset (arcsec)")
    a = ax[2]
    a.axhline(5,color=TEST,ls="--",lw=1.6)
    a.text(.495,5.22,"Predicted ratio of 5",color=TEST,fontsize=9.5)
    a.plot(d.mass,d.low_response_limit_ratio,"o-",color="#AC7B1F",label="Reduced throughput",ms=5)
    a.plot(d.mass,d.limit_ratio,"o-",color=TEAL,label="Nominal calibration",ms=5)
    a.set(xlim=(.46,1.16),ylim=(0,6.65),xlabel="White dwarf mass (solar masses)",
          ylabel="Shock luminosity / infrared scale",yticks=[0,1,2,3,4,5,6])
    a.set_title("95% upper limits for a steady shock",loc="left",fontsize=11.5,pad=10)
    a.grid(axis="y",color=GRID,lw=.75)
    a.legend(loc="upper left",bbox_to_anchor=(0,1.01),ncol=2,columnspacing=.9,handlelength=1.35,
             handletextpad=.45,borderaxespad=.25,fontsize=8.5)
    handles = [Line2D([],[],ls="",color=SOFT,marker="o",ms=6,label="0.3–3 keV"),
               Line2D([],[],ls="",color=HARD,marker="D",ms=6,label="3–8 keV"),
               Line2D([],[],ls="",markeredgecolor=TEAL,markerfacecolor="none",marker="s",ms=8,label="AllWISE field source"),
               Line2D([],[],ls="--",color="#8D9FAE",lw=1,label="24″ check aperture")]
    fig.legend(handles=handles,ncol=4,loc="lower left",bbox_to_anchor=(.05,.026),handlelength=1.2,
               handletextpad=.45,columnspacing=1.1,fontsize=9.5)
    fig.text(.667,.06,"Neither visit covered the 2010 infrared state.",size=10.2,color=DIM)
    fig.savefig(ROOT/"swift.png",dpi=163,facecolor="white")


if __name__=="__main__":
    main()
