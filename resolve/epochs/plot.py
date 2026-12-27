"""Show all events including negative and weakly weighted contrasts."""
from data import HERE,np,pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

z=pd.read_csv(HERE/"events.csv").query('mask=="all"')
w=pd.read_csv(HERE/"coverage.csv").query('mask=="all"')
ink,teal,grey,orange="#18304A","#006C72","#77828F","#AC510C"
plt.rcParams.update({"text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink,
                     "axes.edgecolor":"#b9c5cb","font.size":11})
fig,ax=plt.subplots(figsize=(11.3,5))
ax.axvspan(14.5,28.5,color="#f2f6f7",zorder=-2)
ax.axvline(14.5,color="#bdcbd3",lw=1)
ax.axhline(0,color="#94a7b3",lw=1)
ax.grid(axis="y",color="#e7ecf0")
ax.vlines(z.event,z.total,z.wing,color="#afbdc7",lw=1)
ax.scatter(z.event,z.total,s=37,facecolors="white",edgecolors=grey,linewidths=1.6,
           label="Full image",zorder=4)
ax.scatter(z.event,z.wing,s=50,color=teal,edgecolors="white",lw=.8,label="Wings",zorder=5)
for i,r in enumerate(w.itertuples()):
    a=.65+14*i
    ax.hlines(r.wing,a,a+13.7,color=orange,lw=2,linestyle=(0,(5,3)),
              label="Pooled wing estimate" if i==0 else None)
    ax.text(a+.2,4.05,f"{r.half.title()} half    {r.wing:.3f}",fontsize=12,weight="bold")
ax.set_xticks(np.arange(1,29))
ax.tick_params(axis="x",labelsize=9)
ax.set(xlim=(.5,28.5),ylim=(-2.95,4.6),xlabel="Published dip number",ylabel="Depth / published depth")
ax.spines[["top","right"]].set_visible(False)
fig.subplots_adjust(left=.085,right=.98,top=.825,bottom=.22)
fig.text(.08,.90,"HD 139139   ·   Which dips drive the wing estimate?",weight="bold",fontsize=17)
fig.legend(*ax.get_legend_handles_labels(),loc="lower center",ncol=3,frameon=False)
fig.savefig(HERE/"events.png",dpi=140)
