"""Show all informative D6 repeat contrasts and conditional sensitivity."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from score import HERE, PROJECT, np, pd

d=pd.read_csv(HERE/"templates.csv").query("det==6 and mode=='channel'")
z=d.merge(pd.read_csv(PROJECT/"binary/phase_inputs.csv")[["key","bjd","star_mJy","west_mJy"]],
          on="key",validate="one_to_one").sort_values("bjd")
data=z[["season","cell","channel","wave"]].copy()
for name in ["star","west"]:
    data[name]=100*np.log(z[name+"_mJy"])
for name in ["orbit","seasonal"]:
    data[name]=100*np.log1p(.0062*z[name])
delta=data.groupby("cell").last()-data.groupby("cell").first()
delta[["season","channel"]]=data.groupby("cell")[["season","channel"]].first()
delta["first"]=z.groupby("cell").key.first()
delta["last"]=z.groupby("cell").key.last()
delta=delta.rename(columns={"wave":"delta_microns"})
delta.to_csv(HERE/"d6.csv",index=True,float_format="%.12g")
assert z.groupby("cell").size().eq(2).all()
r=pd.read_csv(HERE/"results.csv").query("source=='star' and det==6")
colors=["#06756f","#bd561c"]
ink="#1b3450"
plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,
                     "font.size":10.5,"axes.titlepad":10})
fig,(a,b)=plt.subplots(1,2,figsize=(11.2,4.7),gridspec_kw={"width_ratios":[2.1,1]})
rows=np.arange(len(delta))
a.axhline(y=0,color="#7e8d96",lw=1)
a.vlines(rows,0,delta.star,color="#8496a7",lw=1.5)
a.scatter(rows,delta.star,color=ink,label="SPHEREx",s=27)
for i,(key,label) in enumerate([("orbit","Orbit"),("seasonal","Seasonal alternative")]):
    a.scatter(rows+.17*(2*i-1),delta[key],label=label,color=colors[i],marker=["o","s"][i],s=22)
    z=r[r.clock==key].sort_values("amplitude")
    vals=100*z.own/z.draws
    bar=b.barh([0+.32*i,1+.32*i],vals,color=colors[i],height=.27)
    for p,value in zip(bar,vals):
        b.text(value-3,p.get_y()+.5*p.get_height(),f"{value:.0f}%",ha="right",va="center",color="white",weight="bold")
for x in [1.5,12.5]:
    a.axvline(x,color="#a4b1bb",ls="--",lw=1)
a.set(xticks=rows,xticklabels=delta.channel.astype(int),xlim=(-.6,13.6),ylim=(-4,8.5),
      ylabel="Later minus earlier log flux × 100",xlabel="D6 channel in each of three seasons")
a.set_title("Repeated D6 measurements versus 0.62% forecasts",loc="left",color=ink)
b.axvline(80,color="#607788",ls="--",lw=1)
b.set(yticks=[.16,1.16],yticklabels=["0.62%","5.7%"],xticks=[0,25,50,75,100],
      xlabel="Injected signals recovered (%)",xlim=(0,102),ylim=(1.68,-.36))
b.set_title("Recovery by amplitude",loc="left",color=ink)
fig.legend(*a.get_legend_handles_labels(),loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(.5,.005))
fig.subplots_adjust(left=.075,right=.965,top=.88,bottom=.26,wspace=.31)
fig.savefig(HERE/"forecasts.png",dpi=145)
