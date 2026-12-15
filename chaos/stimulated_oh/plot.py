"""Display derived numbers only. No raw-data access or tuning."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from parkes import ROOT,read
from paper import calibrate

navy="#173346"
teal="#00766c"
rust="#a6481b"
gray="#677e90"
plt.rcParams.update({"font.size":9,"axes.spines.right":False,"axes.spines.top":False,
                     "axes.spines.left":False,"axes.spines.bottom":False,"axes.titleweight":"bold",
                     "text.color":navy,"xtick.color":"#405265","ytick.color":"#405265"})
fig,(a,b,c)=plt.subplots(1,3,figsize=(12.7,4.35),gridspec_kw={"width_ratios":[1.07,1.08,.94]})
fig.subplots_adjust(left=.07,right=.975,top=.685,bottom=.228,wspace=.31)
fig.text(.032,.907,"B1641−45   /   A weak amplifier on the pulsar sightline",fontsize=16,weight="bold")
fig.text(.032,.823,"A narrow OH excess appears near the published velocity. The separate modulation check has much less sensitivity.",fontsize=10)
d=json.loads((ROOT/"published.json").read_bytes())
for r,col in zip(read("published_response.csv"),(teal,rust)):
    key=r["line_mhz"]
    v,y=calibrate(key,np.asarray(d["window_markers"][key]))
    side=(abs(v+45)>=8)&(abs(v+45)<=20)
    val=y/np.polyval(np.polyfit(v[side],y[side],1),v)-1
    mask=abs(v+45)<6
    a.scatter(v[mask],100*val[mask],s=7,color=col,alpha=.52)
    t=np.linspace(-51,-39,300)
    fit=(float(r["fit_gain"])-1)*np.exp(-4*np.log(2)*((t-float(r["fit_center_kms"]))/float(r["fit_fwhm_kms"]))**2)
    a.plot(t,100*fit,color=col,lw=2,label=f"{key} MHz")
a.axhline(0,color=gray,lw=.7)
a.set(xlim=(-51,-39),ylim=(-8.7,8),xlabel="LSR velocity (km/s)",ylabel="Pulsed excess (%)")
a.set_xticks([-50,-45,-40])
a.set_title("Published 2004 spectra",loc="left",pad=12)
a.legend(loc="upper left",frameon=False,fontsize=8)
labels=["A","B","C","D","E","F","G"]
rows=read("gains.csv")[:3]+read("new_gains.csv")[:4]
y=np.arange(7)
b.axvline(0,color=gray,lw=.7)
b.axvline(5,color=teal,alpha=.6,ls=":",lw=1.4)
for j,r in enumerate(rows):
    v=100*float(r["excess"])
    err=100*max(float(r["group_se"]),float(r["control_sd"]))
    b.errorbar(v,j,xerr=err,fmt="o",color=teal,capsize=2,ms=5)
    b.scatter(100*float(r["half_cycle"]),j,marker="x",c=gray,zorder=3)
b.set_yticks(y,labels)
b.invert_yaxis()
b.set_xlim(-6,13)
b.set_xticks([-5,0,5,10])
b.set_xlabel("Fitted pulsed excess (%)")
b.set_title("Seven Parkes dates",loc="left",pad=12)
b.text(.0,-.315,"●  Pulse       ×  Half-cycle control",transform=b.transAxes,fontsize=8,color=gray)
data=[r for r in read("new_modulation.csv") if r["group"]=="screened"]
x=np.arange(4)
c.bar(x,100*np.array([float(r["recovered"]) for r in data]),width=.55,color=[navy,teal,teal,teal])
for k,r in enumerate(data):
    c.plot([k-.33,k+.33],[100*float(r["threshold"])]*2,color=rust,lw=2.3)
c.set_xticks(x,["None","1%","10%","100%"])
c.set_ylim(-1.3,6.7)
c.set_xlabel("Injected seed variation")
c.set_title("D–G alternating excess",loc="left",pad=12)
c.set_ylabel("Fraction of seed (%)")
c.axhline(0,color=gray,lw=.7)
c.text(.0,-.315,"Orange marks each decision threshold.",transform=c.transAxes,fontsize=8,color=rust)
fig.text(.032,.026,"Dots at left come from the authors’ vector plots. The centre bars show the larger of the block error and the displaced-frequency scatter.",fontsize=8.5)
fig.savefig(ROOT/"response.png",dpi=145)
