"""Render forecasts and the held-out residual calibration."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
s = pd.read_csv(ROOT / "summary.csv").query("model == 'orbit'").set_index("series")
u = pd.read_csv(ROOT / "uncertainty.csv").query("source == 'resampled'").set_index("series")
w = pd.read_csv(ROOT / "forecasts.csv").query("model == 'orbit' and series == 'W2' and not selected")
o = pd.read_csv(ROOT / "paired.csv").query("model == 'orbit' and not selected")
dark, blue, red, gray = "#20374c", "#096f79", "#b7471b", "#476175"
plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"axes.spines.left":False,
                     "text.color":dark,"axes.labelcolor":dark,"axes.edgecolor":"#9faebb",
                     "xtick.color":gray,"ytick.color":dark,"font.size":10.5})
fig,(a,b) = plt.subplots(1,2,figsize=(11.4,4.7))
fig.subplots_adjust(left=.11,right=.965,top=.75,bottom=.215,wspace=.31)
fig.text(.037,.9,"LHS 1817    /    The orbit predicts opposite changes in optical and infrared light",
         weight="bold",fontsize=15)
fig.text(.037,.836,"24 September 2015    •    Fits exclude the whole optical night and the entire infrared visit.",
         color=gray,fontsize=11)
a.set_title("Observed change and orbital forecast",loc="left",weight="bold",fontsize=11)
a.axvline(0,color="#aec2cd",lw=1)
for y,k in zip([2,1,0],["ME2","ME6","W2"]):
    item, ci = s.loc[k],u.loc[k]
    a.hlines(y+.092,ci.low,ci.high,color=blue,lw=3)
    a.scatter(item.predicted,y+.092,s=54,color=blue,label="Forecast" if y==2 else None)
    a.scatter(item.measured,y-.092,s=56,marker="D",color=red,label="Measured" if y==2 else None)
    for x,dy,c in [(item.measured,-.092,red),(item.predicted,.092,blue)]:
        pos = x if c == red else (ci.low if x < 0 else ci.high)
        a.text(pos+np.sign(x)*.1,y+dy,f"{x:+.2f}",color=c,
               ha="right" if x < 0 else "left",va="center",fontsize=9)
a.set(yticks=[0,1,2],yticklabels=["W2","MEarth 6","MEarth 2"],xlim=(-2.25,3),ylim=(-.5,2.52),
      xlabel="Change in 100 × ln(flux)")
a.legend(loc="upper right",frameon=False)
b.set_title("How often was the forecast error this large?",loc="left",weight="bold",fontsize=11)
for d,k,c,label in [(o,"paired",blue,"Optical mean"),(w,"W2",red,"W2")]:
    d = d.assign(miss=abs(d.residual)).sort_values("miss")
    wt = 1/d.groupby("unit").unit.transform("size")
    y = (1-wt.cumsum()/wt.sum())*100
    b.step(np.r_[0,d.miss],np.r_[100,y],where="post",color=c,lw=1.9,label=label)
    x0 = abs(s.loc[k].residual)
    y0 = 100*s.loc[k].as_large
    b.scatter(x0,y0,color=c,edgecolor="white",s=74,zorder=3)
    b.text(x0+.16,y0+2.7,f"{y0:.1f}%",color=c,weight="bold")
b.set(xlabel="Absolute forecast error in 100 × ln(flux)",xlim=(-.14,1.03*max(abs(w.residual))),
      ylim=(-4,108),yticks=[0,25,50,75,100],yticklabels=["0%","25%","50%","75%","100%"])
b.legend(frameon=False,loc="upper right")
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#e6edf2")
    ax.tick_params(length=0,pad=5)
fig.text(.037,.04,"Left bars show the central 95% of refitted forecasts. Right dots mark this night against 14 other nights and 20 other visits.",
         color=gray,fontsize=9.6)
fig.savefig(ROOT / "night.png",dpi=145)
