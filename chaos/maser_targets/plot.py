"""Descriptive plot of the fixed confirmation excerpt. No voltage or network access."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from source import HERE,read

data,curves=read("results.csv"),read("coherence.csv")
plt.rcParams.update({"font.size":10,"axes.spines.right":False,"axes.spines.top":False,
                     "axes.spines.left":False,"axes.spines.bottom":False,"axes.titleweight":"bold",
                     "text.color":"#173044","xtick.color":"#405265","ytick.color":"#405265"})
fig,(a,b)=plt.subplots(1,2,figsize=(11.6,4.2),gridspec_kw={"width_ratios":[.86,1.14]})
fig.subplots_adjust(left=.118,right=.97,top=.75,bottom=.22,wspace=.31)
fig.text(.032,.908,"W3(OH) in 2016   /   Three lines clear the power cut",fontsize=16,weight="bold")
fig.text(.032,.831,"GBT complex voltages   ·   fixed confirmation bins   ·   0.705 s on W3 and 0.716 s on the off-axis methanol field",fontsize=10)
c1,c2,neutral="#00766c","#a54712","#8894a3"
y=np.arange(5)
a.barh(y-.15,[float(x["contrast"]) for x in data],.27,color=c1,label="Pointing")
a.barh(y+.15,[float(x["other_contrast"]) for x in data],.27,color=neutral,label="Other direction")
a.axvline(1.5,color="#9b5727",linestyle=":",lw=1.5)
a.set_yticks(y,["OH 1612","OH 1665","OH 1667","OH 1720","CH₃OH 6668"])
a.invert_yaxis()
a.set_xlim(0,7.3)
a.set_xlabel("Power divided by adjacent-band mean")
a.legend(loc="lower right",frameon=False,fontsize=9)
for i,line in enumerate(("1665","1667")):
    for p in (0,1):
        v=[x for x in curves if x["line"]==line and x["band"]=="on" and int(x["pol"])==p]
        b.plot([float(x["us"]) for x in v],[float(x["correlation"]) for x in v],
               label=f"{line} MHz, pol {p}",color=(c1,c2)[i],marker="o",ms=3.5,
               lw=1.65,ls="--" if p else "-")
control=[max(float(x["correlation"]) for x in curves if x["band"]!="on" and
             x["line"] in ("1665","1667") and int(x["lag"])==k) for k in range(1,33)]
b.fill_between([float(x["us"]) for x in v],0,control,color="#d7dfe5",label="Largest control")
b.set(xlim=(50,970),ylim=(0,.43),xlabel="Lag (µs)",ylabel="Field correlation magnitude")
b.legend(loc="upper right",frameon=False,fontsize=9)
b.grid(axis="y",lw=.6,color="#e1e7eb")
fig.text(.032,.037,"The dotted vertical line shows the 1.5× power cut. Both intervals also require ≥1.3× the contrast in the other direction.",fontsize=9)
fig.savefig(HERE/"summary.png",dpi=154)
