"""Plot the measured event coefficients and the shift distribution."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
e, s = (pd.read_csv(here / (name+".csv")).query('name=="HD 139139"') for name in ("events","shifts"))
ink, teal, orange, grey = "#153744", "#168277", "#BD4B2D", "#d9e3e5"
plt.rcParams.update({"axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":grey,
                     "text.color":ink, "axes.labelcolor":ink, "xtick.color":ink, "ytick.color":ink})
fig,(a,b) = plt.subplots(1,2,figsize=(12,4),gridspec_kw={"width_ratios":[2,1]})
fig.subplots_adjust(left=.07,right=.97,bottom=.18,top=.76,wspace=.23)
fig.text(.07,.89,"HD 139139   /   Both ends lost light in 26 of 28 event windows",fontsize=17,weight="bold")
a.axhline(0,color=ink,lw=.9)
for field,offset,color in [("lower",-.19,teal),("upper",.19,orange)]:
    a.bar(e.event+offset,e[field],.38,color=color,label=field.capitalize()+" rows")
a.set(xlabel="Published event number", ylabel="Loss / published depth",xlim=(0,29),ylim=(-.31,.76))
a.set_xticks([1,4,8,12,16,20,24,28])
a.legend(frameon=False,loc="upper left",ncol=2)
b.hist(100*s.paired.iloc[1:],bins=np.arange(0,101,5),color="#83a6ae",rwidth=.9)
b.axvline(100*s.paired.iloc[0],color=orange,lw=2)
b.text(.63,.9,"Observed\n92.9%",transform=b.transAxes,color=orange,va="top")
b.set(xlabel="Both ends positive (%)",ylabel="Shifted schedules",xlim=(0,100))
fig.savefig(here/"ends.png",dpi=140)
