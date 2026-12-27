"""Locations of the probes and separation of the two event-level limits."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fetch import HERE, TARGET, np, pd

d=pd.read_csv(HERE/"geometry.csv").set_index("epic")
s=pd.read_csv(HERE/"stars.csv").set_index("epic")
e=pd.read_csv(HERE/"events.csv")
blue,brick,ink="#167f86","#c46325","#193953"
plt.rcParams.update({"font.size":10.2,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.titlepad":10})
fig=plt.figure(figsize=(12,5.8))
grid=fig.add_gridspec(2,2,width_ratios=[1,1.27],wspace=.3,hspace=.45)
a=fig.add_subplot(grid[:,0])
a.scatter(d.left+.5*(d.width-1),d.bottom+.5*(d.height-1),s=7,color="#c5cfd7",lw=0)
a.axvline(550,lw=1,color=brick,alpha=.7)
bright=s[s.row_column!=550]
a.scatter(bright.column,[np.mean([int(y) for y in u.split()]) for u in bright.rows],
          s=30,c=blue,marker="o",zorder=3,label="22 bright stars")
a.scatter([550,550],[626.5,951],s=64,c=brick,marker="D",edgecolor="white",zorder=4,label="Other rows of column 550")
a.scatter(550,230.5,s=180,c=ink,marker="*",zorder=5,label="HD 139139")
a.set(xticks=[100,300,550,800,1000],yticks=[0,250,500,750,1000],
      xlabel="Detector column",ylabel="Detector row",xlim=(0,1120),ylim=(-10,1060))
a.set_title("Campaign 15  /  Channel 42",loc="left",color=ink)
a.legend(loc="upper center",bbox_to_anchor=(.46,-.15),ncol=2,fontsize=9,frameon=False)
for j,(key,label,col,high) in enumerate([("physical","Same additive loss in column 550",brick,1.23),
                                         ("bright","Same fractional loss across bright stars",blue,4.35)]):
    p=fig.add_subplot(grid[j,1])
    z=e[e.model==key]
    p.axhline(1,lw=1.2,color=ink,ls="--")
    p.vlines(z.event,0,z.upper,color="#c4cbd0",lw=1)
    for state in [True,False]:
        q=z[z.supported==state]
        p.scatter(q.event,q.upper,facecolors=col if state else "white",edgecolors=col,
                  s=32,linewidth=1.4,zorder=3)
    p.set(xlim=(.5,28.5),ylim=(0,high),xticks=[1,5,10,15,20,25,28],ylabel="Upper envelope")
    p.set_title(label,loc="left",color=ink)
    if j:
        p.set_xlabel("K2 event number")
fig.text(.728,.07,"Filled points meet the sensitivity rule. The dashed line marks\nthe full listed depth. Envelopes use shifted event times.",
         fontsize=9.4,color=ink,ha="center")
fig.subplots_adjust(left=.077,right=.986,bottom=.23,top=.9)
fig.savefig(HERE/"neighbors.png",dpi=145)
