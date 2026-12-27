"""Render native pixel cutouts before the correction, and the contrast by method."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
dark, red, blue, gray = "#18384d", "#b7471b", "#056d71", "#476175"
plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,
                     "text.color":dark,"axes.labelcolor":dark,"axes.edgecolor":"#9faebb",
                     "xtick.color":gray,"ytick.color":dark,"font.size":10.5})
stamps = pd.read_csv(ROOT / "stamps.csv.gz")
names = pd.read_csv(ROOT / "target.csv").query("mode=='core' and radius==3.5")
cmap = plt.get_cmap("magma").copy()
cmap.set_bad("#21d5d7")


def panel(ax, idx, radius=False):
    g = stamps[stamps["index"]==idx]
    image = g.value.mask(g.bad).to_numpy().reshape(13,13)
    ax.imshow(image, origin="lower", norm=PowerNorm(.35,vmin=0,vmax=7600),
              interpolation="nearest",cmap=cmap)
    if radius:
        ax.add_patch(plt.Circle((-g.dx.iloc[0],-g.dy.iloc[0]),3.5,edgecolor="white",lw=1,fill=False))
    ax.set_xticks([])
    ax.set_yticks([])
    row = names[names["index"]==idx].iloc[0]
    ax.set_title(f"{row.scan_id}  /  {row.frame_num:03d}",fontsize=10)


if __name__ == "__main__":
    fig, grid = plt.subplots(3,5,figsize=(10,6))
    for j, ax in enumerate(grid.flat):
        if j<13:
            panel(ax,j,True)
        else:
            ax.set_visible(False)
    fig.tight_layout()
    (ROOT / "scratch").mkdir(exist_ok=True)
    fig.savefig(ROOT / "scratch/gallery.png",dpi=100)
    plt.close(fig)
    fig=plt.figure(figsize=(11.1,4.4))
    fig.text(.035,.90,"LHS 1817    /    NEOWISE lost a central pixel during scan 63976a",
             weight="bold",fontsize=15)
    fig.text(.035,.821,"NEOWISE W2, September 2015    •    Cyan marks rejected pixels. Circles show the 3.5-pixel aperture.",
             fontsize=10.5,color=gray)
    for j,idx in enumerate([2,9,10]):
        ax = fig.add_axes([.036+.172*j,.29,.154,.43])
        panel(ax,idx,True)
        ax.set_xlabel(["Earlier scan","First of pair","Second of pair"][j],labelpad=7)
    a = fig.add_axes([.705,.26,.267,.46])
    d = pd.read_csv(ROOT / "contrasts.csv")
    d = d[(d["mode"]=="core") & ((d.method=="surface")|((d.method=="profile")&(d.radius==3.5)))]
    d = d.sort_values(["method","radius"])
    a.axvline(0,color=gray,lw=1)
    for i, x in enumerate(d.pair):
        color = red if x<0 else blue
        y = 3-i
        a.hlines(y,0,x,color=color,lw=2)
        a.scatter(x,y,color=color,s=44)
        a.text(x-.08 if x<0 else x+.08,y,f"{x:+.2f}",ha="right" if x<0 else "left",
               va="center",fontsize=10,color=color)
    a.spines["left"].set_visible(False)
    a.set(yticks=[3,2,1,0],yticklabels=["Catalog fit","2 pixels","3.5 pixels","5 pixels"],
          xticks=[-1.5,-1,-.5,0,.5],ylim=(-.55,3.55),xlim=(-2.05,1))
    a.set_title("Change across the pair",fontsize=11,weight="bold")
    a.set_xlabel("100 × ln(later flux / earlier flux)")
    a.tick_params(length=0,pad=4)
    fig.text(.035,.055,"Native images before correction. The reconstructed change depends on aperture size and is smaller than the errors seen in tests on other stars.",
             color=gray,fontsize=9.6)
    fig.savefig(ROOT / "visit.png",dpi=145)
