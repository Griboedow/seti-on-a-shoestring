"""Show the paired clock contrasts and the separate orbital double wave."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
raw=pd.read_csv(ROOT/"results.csv").query("weight=='group'")
matched=pd.read_csv(ROOT/"matched_results.csv").query("source=='difference'")
d=pd.concat([raw[raw.source=="photometry"],
             raw.query("source=='neighbor' and band=='g'"),matched], ignore_index=True)
y=np.arange(len(d))
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.spines.left":False,"axes.titlepad":14})
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={"width_ratios":[1.25,1]})
c1,c2,ink="#056e77","#bb5418","#173451"
for p in (a,b):
    p.axvline(0,color="#758490",lw=1)
    p.axhline(2.5,color="#c4cbd0",lw=1)
    p.set(yticks=y,ylim=(4.5,-.5))
    p.tick_params(axis="y",length=0)
a.set_yticklabels(["LHS 1817 G","BP","RP","Field star G","G minus field"])
b.set_yticklabels([])
for key,k,color,mark,label in [("orbit",-.135,c1,"o","7.438 h orbit"),
                               ("seasonal",.135,c2,"s","7.451 h rival")]:
    a.errorbar(100*d[key],y+k,xerr=100*d[key+"_se"],color=color,fmt=mark,
               elinewidth=1.6,capsize=3,markersize=6,label=label)
a.set_title("One wave per cycle",loc="left",color=ink)
a.set(xlabel="Cosine at each 2010 W2 peak (%)",xlim=(-.85,.9),xticks=[-.8,-.4,0,.4,.8])
a.legend(ncol=2,frameon=False,loc="lower center",bbox_to_anchor=(.5,1.14))
b.set_title("Two waves per orbit",loc="left",color=ink)
b.errorbar(100*d.cos2,y,xerr=100*d.cos2_se,color=ink,fmt="D",elinewidth=1.6,capsize=3,markersize=6)
b.set(xlabel="Cosine at conjunction (%)",xlim=(-.85,.065),xticks=[-.8,-.6,-.4,-.2,0])
fig.subplots_adjust(left=.15,right=.98,bottom=.24,top=.76,wspace=.16)
fig.text(.53,.04,"Bars show one group jackknife error. The last row uses only paired transits.",
         ha="center",color=ink)
fig.savefig(ROOT/"optical.png",dpi=145)
