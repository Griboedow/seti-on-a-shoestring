"""Aperture robustness and angular separation of the two frozen clocks."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parent
navy,teal,gray = "#203551","#087D79","#66758b"
plt.rcParams.update({"font.size":11,"text.color":navy,"axes.labelcolor":navy,
                     "xtick.color":navy,"ytick.color":navy,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.edgecolor":"#b9c9d6"})
fig,(a,b) = plt.subplots(1,2,figsize=(11.6,4.7),gridspec_kw={"width_ratios":[1.02,1.22]})
fig.subplots_adjust(left=.15,bottom=.22,right=.97,top=.81,wspace=.31)
s = pd.read_csv(ROOT/"scores.csv").query("filled and group=='all'")
for i,(rad,method,color) in enumerate([(3.5,"surface",teal),(3.5,"catalog",gray),
                                        (2.,"surface",teal),(5.,"surface",teal)]):
    row = s[(s.radius==rad)&(s.method==method)].iloc[0]
    a.plot([row.low,row.high],[3-i]*2,color=color,lw=2.3)
    a.scatter([row.cosine],[3-i],color=color,s=52,zorder=4)
a.set_yticks(range(4),["5 pixels*","2 pixels","Catalog¹","3.5 pixels"])
a.set_ylim(-.6,3.55)
a.set_xlim(-.0005,.009)
a.axvline(0,c=gray,lw=1,ls="--")
a.xaxis.set_major_formatter(PercentFormatter(1,decimals=1))
a.set_title("2014–24 light at the old phase",loc="left",weight="bold",fontsize=13,pad=14)
a.set_xlabel("Projection and 95% visit resampling range",labelpad=9)
op = pd.read_csv(ROOT/"opposition.csv").iloc[-1]
clocks = pd.read_csv(ROOT.parents[1]/"pair/clock/clocks.csv").query(
    "family=='orbit' or (family=='annual' and offset==-2)")
hours = np.linspace(-5,5,600)
for i,(clock,color,label) in enumerate(zip(clocks.itertuples(),[teal,navy],["Orbit","Seasonal alternative"])):
    angle = 2*np.pi*clock.frequency*hours/24
    if i:
        angle += np.pi-2*np.pi*(op.peak_bjd-op.opposition_bjd)*2/365.25
    b.plot(hours,.0047*np.cos(angle),color=color,label=label,lw=2.3,ls="--" if i else "-")
b.axhline(0,c=gray,lw=.8)
b.yaxis.set_major_formatter(PercentFormatter(1,decimals=1))
b.set_xlim(-5,5)
b.set_ylim(-.0058,.0076)
b.set_xlabel("Hours from BJD 2461758.8736 (TDB)",labelpad=9)
b.set_title("19 December 2027 predictions",loc="left",weight="bold",fontsize=13,pad=14)
b.legend(loc="upper center",ncol=2,frameon=False,fontsize=10)
for axis in [a,b]:
    axis.set_axisbelow(True)
    axis.grid(color="#e6edf2",axis="x")
fig.text(.15,.037,"¹ Same dates as the 3.5-pixel sums.    * Fewer defect checks at 5 pixels.    Forecasts assume stable phase and 0.47% amplitude.",size=9,color=gray)
fig.savefig(ROOT/"direct.png",dpi=160,facecolor="white")
